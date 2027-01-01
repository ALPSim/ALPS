/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/


// alps/model/fcidump.hpp: write an ALPS fermion model as an FCIDUMP file.
//
// FCIDUMP (Knowles and Handy, Comput. Phys. Commun. 54, 75 (1989)) is the
// integral format read by quantum chemistry ED, CI and DMRG codes (PySCF,
// Molpro, Block2, Dice, NECI, ...). It holds a spin-independent Hamiltonian
//
//   H = E_core + sum_{pq,a} h_pq c+_{p,a} c_{q,a}
//       + 1/2 sum_{pqrs,ab} (pq|rs) c+_{p,a} c+_{r,b} c_{s,b} c_{q,a}
//
// with spins a, b and one spatial orbital per ALPS site.
//
// The integrals are not derived from the model's term strings. They are read
// off the matrix ALPS itself builds (hamiltonian_matrix, with site, bond and
// n-site terms), in the sectors with at most one up and one down electron:
//
//   (Nup,Ndown) = (0,0):  E_core           = <0|H|0>
//                 (1,0):  h_pq             = <p up|H|q up> - E_core delta_pq
//                 (1,1):  (pq|rs)          = <p up, r down|H|q up, s down> - ...
//
// so the FCIDUMP follows ALPS's operator definitions and fermion signs by
// construction. An ALPS model need not be of this form (spin-dependent
// couplings, three-body n-site terms, ...). export_fcidump then rebuilds every
// sector with up to `check` electrons from the integrals and compares it with
// ALPS's matrix, element by element; any difference is an error and no file
// is written. An n-site term that acts on more than `check` electrons at once,
// which those sectors do not show, is an error too.
//
// export_general_fcidump writes models that mix or split the two spins
// (spin-orbit coupling, Zeeman and transverse fields), with real or complex
// couplings, over spin orbitals instead; see "Spin-orbital export" below.

#ifndef ALPS_MODEL_FCIDUMP_HPP
#define ALPS_MODEL_FCIDUMP_HPP

#include <alps/lattice.h>
#include <alps/model.h>
#include <alps/model/hamiltonian_matrix.hpp>
#include <alps/model/model_helper.h>
#include <alps/parameter.h>
#include <filesystem>
#include <boost/lexical_cast.hpp>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace alps {
namespace fcidump {


typedef Eigen::SparseMatrix<double, Eigen::RowMajor, std::ptrdiff_t> sparse_matrix;
typedef alps::hamiltonian_matrix<sparse_matrix> hamiltonian;

// A Slater determinant: occupied spin orbitals (modes) in ascending order.
// Mode 2*site is up, 2*site+1 is down: site-major, up before down, the order
// in which ALPS counts fermion signs.
typedef std::vector<int> det;

// Apply ops (rightmost first) to d. Each op is (creation?, mode). Returns
// false if the result is zero; otherwise d is the result and sign its sign
// relative to the ordered product of creators.
inline bool apply(const std::vector<std::pair<bool, int> >& ops, det& d, int& sign)
{
  for (std::size_t k = ops.size(); k-- > 0;) {
    bool create = ops[k].first;
    int m = ops[k].second;
    det::iterator it = std::lower_bound(d.begin(), d.end(), m);
    bool occupied = it != d.end() && *it == m;
    if (occupied == create)
      return false;
    if ((it - d.begin()) % 2)
      sign = -sign;
    if (create)
      d.insert(it, m);
    else
      d.erase(it);
  }
  return true;
}

inline std::string not_fixed()
{
  return "the model's BASIS does not fix Nup and Ndown from Nup_total and "
         "Ndown_total (it needs <CONSTRAINT quantumnumber=\"Nup\" "
         "value=\"Nup_total\"/> and the same for Ndown); a model that mixes "
         "the spins can be written over spin orbitals with alps2fcidump --general";
}

inline std::string not_fermion(std::size_t site)
{
  return "site " + boost::lexical_cast<std::string>(site) +
         " does not use a spin-1/2 fermion basis with quantum numbers "
         "Nup and Ndown (e.g. BASIS \"fermion\"); FCIDUMP needs one "
         "spatial orbital per site";
}

// An ALPS basis state of spin-1/2 fermion sites as a determinant.
template <class STATE>
det state_det(const alps::basis_states_descriptor<short>& basis, const STATE& state)
{
  det d;
  for (std::size_t s = 0; s < basis.size(); ++s) {
    const alps::SiteBasisDescriptor<short>& sb = basis.get_site_basis(s);
    std::size_t iu = alps::get_quantumnumber_index("Nup", sb);
    std::size_t id = alps::get_quantumnumber_index("Ndown", sb);
    if (iu == sb.size() || id == sb.size() || basis[s].size() != 4)
      throw std::runtime_error(not_fermion(s));
    int u = alps::to_double(alps::get_quantumnumber(basis[s][state[s]], iu));
    int dn = alps::to_double(alps::get_quantumnumber(basis[s][state[s]], id));
    if (u) d.push_back(2 * s);
    if (dn) d.push_back(2 * s + 1);
  }
  return d;
}

// ALPS's matrix h. The sectors are fixed by this file, not by the user, so the
// advice of ALPS's error for a term that leaves one does not apply. by_n: the
// sectors fix N alone, not Nup and Ndown.
template <class H>
const typename H::matrix_type& sector_matrix(const H& h, bool by_n)
{
  try {
    return h.matrix();
  } catch (const alps::leaves_sector& e) {
    if (by_n)
      throw std::runtime_error(e.change() + "; an FCIDUMP holds only terms that conserve N");
    throw std::runtime_error(
        e.change() + ", but the model's BASIS fixes Nup and Ndown. A term that conserves N "
        "can be written with alps2fcidump --general and a BASIS that fixes N alone "
        "(<CONSTRAINT quantumnumber=\"N\" value=\"N_total\"/>), such as \"alternative fermion\"; "
        "a term that changes N has no FCIDUMP");
  }
}

// The most creation and annihilation operators in one normal-ordered term of
// a single-site operator, given as op[in] = {(out, value)}. up and down are
// the occupations of the local states. ALPS applies c_down on a site with an
// up electron with the sign of up before down.
template <class T>
std::pair<int, int> site_operator_degree(
    const std::vector<std::vector<std::pair<std::size_t, T> > >& op,
    const std::vector<int>& up, const std::vector<int>& down, double tol)
{
  T m[2][2][2][2] = {};   // m[up out][down out][up in][down in]
  for (std::size_t in = 0; in < op.size(); ++in)
    for (std::size_t e = 0; e < op[in].size(); ++e) {
      const std::size_t out = op[in][e].first;
      const bool sign = up[in] && up[out] && down[in] != down[out];
      m[up[out]][down[out]][up[in]][down[in]] = sign ? -op[in][e].second : op[in][e].second;
    }
  std::pair<int, int> degree(0, 0);
  // m of c+... c... n_up^u n_down^d follows by inclusion and exclusion over the
  // occupied orbitals (spectators) that the operator leaves alone.
  for (int uo = 0; uo < 2; ++uo)
    for (int dn_o = 0; dn_o < 2; ++dn_o)
      for (int ui = 0; ui < 2; ++ui)
        for (int di = 0; di < 2; ++di) {
          const int u = uo && ui, d = dn_o && di;
          T c = T();
          for (int a = 0; a <= u; ++a)
            for (int b = 0; b <= d; ++b)
              c += ((a + b) % 2 ? -1. : 1.) * m[uo - a][dn_o - b][ui - a][di - b];
          if (std::abs(c) > tol) {
            degree.first = std::max(degree.first, uo + dn_o);
            degree.second = std::max(degree.second, ui + di);
          }
        }
  return degree;
}

// Refuse a model with an n-site term that acts on more electrons at once than
// the sectors compared by verify hold: it would be left out of the file
// unnoticed. Site and bond terms act on at most four electrons, the default
// check, and are not looked at here. p are the parameters of a sector of H.
template <class H>
void check_nsite_terms(const alps::Parameters& p, int checked, double tol)
{
  typedef typename H::value_type value_type;
  alps::graph_helper<> g(p);
  alps::model_helper<> m(g, p, false, true);
  if (g.nsite_groups().empty() || !m.model().has_nsite_terms())
    return;
  const H h(p);
  std::set<std::pair<unsigned int, std::vector<unsigned int> > > done;
  for (std::size_t k = 0; k < g.nsite_groups().size(); ++k) {
    const alps::nsite_group& group = g.nsite_groups()[k];
    std::vector<unsigned int> types;
    for (std::size_t r = 0; r < group.sites.size(); ++r)
      types.push_back(g.site_type(group.sites[r]));
    if (!done.insert(std::make_pair(group.type, types)).second)
      continue;
    const alps::NSiteOperator term = m.model().nsite_term(group.type);
    if (term.term().empty())
      continue;
    std::vector<std::vector<int> > up(types.size()), down(types.size());
    for (std::size_t r = 0; r < types.size(); ++r) {
      const alps::SiteBasisDescriptor<short>& sb = m.model().basis().site_basis(types[r]);
      const alps::site_basis<short> states(sb);
      const std::size_t iu = alps::get_quantumnumber_index("Nup", sb);
      const std::size_t id = alps::get_quantumnumber_index("Ndown", sb);
      for (std::size_t s = 0; s < states.size(); ++s) {
        up[r].push_back(int(alps::to_double(alps::get_quantumnumber(states[s], iu))));
        down[r].push_back(int(alps::to_double(alps::get_quantumnumber(states[s], id))));
      }
    }
    const alps::nsite_matrix<value_type> mat = h.local_matrix(term, group);
    for (std::size_t q = 0; q < mat.products.size(); ++q) {
      const typename alps::nsite_matrix<value_type>::product_type& product = mat.products[q];
      if (std::abs(product.coef) <= tol)
        continue;
      int created = 0, annihilated = 0;
      for (std::size_t r = 0; r < product.ops.size(); ++r)
        if (product.ops[r] >= 0) {
          const std::pair<int, int> d =
              site_operator_degree(mat.locals[product.ops[r]], up[r], down[r], tol);
          created += d.first;
          annihilated += d.second;
        }
      const int electrons = std::max(created, annihilated);
      if (electrons > checked) {
        std::ostringstream o;
        o << "the <NSITETERM> of type " << group.type << " has a product that acts on " << electrons
          << " electrons at once; an FCIDUMP holds only two-body terms, and the check with up to "
          << checked << " electrons cannot see this one. If such products cancel, "
          << "alps2fcidump --check " << electrons << " confirms it";
        throw std::runtime_error(o.str());
      }
    }
  }
}

struct sector {
  std::vector<det> dets;               // ALPS basis state i as a determinant
  std::map<det, std::size_t> index;
  std::vector<std::map<std::size_t, double> > rows;  // nonzeros of ALPS's H
};

class extractor {
public:
  explicit extractor(const alps::Parameters& p) : parms_(p), n_(0) {}

  // Refuse, before any basis is enumerated, a site basis without Nup and
  // Ndown, and a BASIS that does not constrain them (every state would be
  // built). Its other constraints would leave sectors incomplete: a
  // constraint of quantum number Q to the parameter Q_total (N_total and
  // Sz_total of "alternative fermion") is lifted by unsetting Q_total, and the
  // values given for N and Sz are kept in totals(). Any other constraint is
  // refused.
  void check_constraints()
  {
    alps::Parameters p(sector_parameters(0, 0));
    alps::model_helper<> m(p);
    alps::model_helper<>::basis_descriptor_type b = m.basis();
    alps::graph_helper<> g(p);
    std::size_t site = 0;
    for (alps::graph_helper<>::site_iterator it = g.sites().first; it != g.sites().second; ++it, ++site) {
      const alps::SiteBasisDescriptor<short>& sb = b.site_basis(g.site_type(*it));
      if (alps::get_quantumnumber_index("Nup", sb) == sb.size() ||
          alps::get_quantumnumber_index("Ndown", sb) == sb.size())
        throw std::runtime_error(not_fermion(site));
    }
    for (std::size_t k = 0; k < b.all_constraints().size(); ++k) {
      const std::string& q = b.all_constraints()[k].first;
      std::string value = boost::lexical_cast<std::string>(b.all_constraints()[k].second);
      if (q == "Nup" || q == "Ndown" || value != q + "_total" || !parms_.defined(value))
        continue;
      if (q == "N" || q == "Sz")
        totals_[q] = alps::evaluate<double>(static_cast<std::string>(parms_[value]),
                                            alps::expression::ParameterEvaluator<double>(parms_));
      parms_.erase(value);
    }
    p = sector_parameters(0, 0);
    b.set_parameters(p);
    bool up = false, down = false;
    for (std::size_t k = 0; k < b.constraints().size(); ++k) {
      const std::string& q = b.constraints()[k].first;
      if (q == "Nup")
        up = true;
      else if (q == "Ndown")
        down = true;
      else {
        std::string value;
        for (std::size_t j = 0; j < b.all_constraints().size(); ++j)
          if (b.all_constraints()[j].first == q)
            value = boost::lexical_cast<std::string>(b.all_constraints()[j].second);
        throw std::runtime_error(
            "the model's BASIS also constrains " + q + " (<CONSTRAINT quantumnumber=\"" +
            q + "\" value=\"" + value + "\"/>) to a fixed value; FCIDUMP export "
            "needs every (Nup,Ndown) sector");
      }
    }
    if (!up || !down)
      throw std::runtime_error(not_fixed());
  }

  // ALPS's Hamiltonian in sector (nup, ndown). The sectors with at most two
  // electrons, used by both extract and verify, are built once; a larger one
  // is valid until the next call.
  const sector& build(int nup, int ndown)
  {
    if (nup + ndown > 2) {
      last_ = sector();
      last_ = make(nup, ndown);
      return last_;
    }
    std::pair<int, int> key(nup, ndown);
    std::map<std::pair<int, int>, sector>::iterator it = small_.find(key);
    if (it == small_.end())
      it = small_.insert(std::make_pair(key, make(nup, ndown))).first;
    return it->second;
  }

  std::size_t sites() const { return n_; }

  void check_nsite(int checked, double tol) const
  { check_nsite_terms<hamiltonian>(sector_parameters(0, 0), checked, tol); }

  // Values the parameters gave N and Sz before check_constraints unset them.
  const std::map<std::string, double>& totals() const { return totals_; }

private:
  // ALPS's Hamiltonian in sector (nup, ndown), basis states as determinants.
  sector make(int nup, int ndown)
  {
    hamiltonian h(sector_parameters(nup, ndown));
    const hamiltonian::basis_states_type& states = h.states_vector();
    const alps::basis_states_descriptor<short>& basis = states.basis();
    n_ = basis.size();

    sector out;
    for (std::size_t i = 0; i < states.size(); ++i) {
      det d = state_det(basis, states[i]);
      int nu = 0, nd = 0;
      for (std::size_t k = 0; k < d.size(); ++k) (d[k] % 2 ? nd : nu)++;
      if (nu != nup || nd != ndown)
        throw std::runtime_error(not_fixed());
      out.index[d] = out.dets.size();
      out.dets.push_back(d);
    }
    double expected = choose(n_, nup) * choose(n_, ndown);
    if (out.dets.size() != expected) {
      std::ostringstream o;
      o << "sector (Nup,Ndown) = (" << nup << "," << ndown << ") has " << out.dets.size()
        << " states instead of " << expected << "; the model's BASIS restricts it "
        << "beyond Nup_total and Ndown_total";
      throw std::runtime_error(o.str());
    }

    const sparse_matrix& m = sector_matrix(h, false);
    out.rows.resize(out.dets.size());
    for (Eigen::Index r = 0; r < m.outerSize(); ++r)
      for (sparse_matrix::InnerIterator c(m, r); c; ++c)
        if (c.value() != 0.)
          out.rows[c.row()][c.col()] = c.value();
    return out;
  }

  alps::Parameters sector_parameters(int nup, int ndown) const
  {
    alps::Parameters p(parms_);
    p["Nup_total"] = nup;
    p["Ndown_total"] = ndown;
    p["CONSERVED_QUANTUMNUMBERS"] = "Nup,Ndown";
    return p;
  }

  static double choose(std::size_t n, int k)
  {
    double c = 1.;
    for (int j = 0; j < k; ++j) c = c * (n - j) / (j + 1);
    return c;
  }

  alps::Parameters parms_;
  std::size_t n_;
  std::map<std::string, double> totals_;
  std::map<std::pair<int, int>, sector> small_;
  sector last_;
};

inline double element(const sector& s, std::size_t i, std::size_t j)
{
  std::map<std::size_t, double>::const_iterator it = s.rows[i].find(j);
  return it == s.rows[i].end() ? 0. : it->second;
}

struct integrals {
  std::size_t n;
  double ecore;
  std::vector<double> h;   // n*n
  std::vector<double> g;   // n^4, chemists' (pq|rs) at ((p*n+q)*n+r)*n+s
  double& H(std::size_t p, std::size_t q) { return h[p * n + q]; }
  double H(std::size_t p, std::size_t q) const { return h[p * n + q]; }
  double& G(std::size_t p, std::size_t q, std::size_t r, std::size_t s)
  { return g[((p * n + q) * n + r) * n + s]; }
  double G(std::size_t p, std::size_t q, std::size_t r, std::size_t s) const
  { return g[((p * n + q) * n + r) * n + s]; }
};

inline std::string orbitals(int p, int q) { std::ostringstream o; o << "(" << p + 1 << "," << q + 1 << ")"; return o.str(); }

inline std::string integral(std::size_t p, std::size_t q, std::size_t r, std::size_t s)
{
  std::ostringstream o;
  o << "(" << p + 1 << " " << q + 1 << "|" << r + 1 << " " << s + 1 << ")";
  return o.str();
}

inline void require(double a, double b, double tol, const std::string& what)
{
  if (std::abs(a - b) > tol) {
    std::ostringstream o;
    o << what << ": " << std::setprecision(12) << a << " vs " << b;
    throw std::runtime_error(o.str());
  }
}

inline integrals extract(extractor& x, double tol)
{
  x.check_constraints();
  integrals I;
  const sector& s00 = x.build(0, 0);
  I.n = x.sites();
  const std::size_t n = I.n;
  I.ecore = element(s00, 0, 0);
  I.h.assign(n * n, 0.);
  I.g.assign(n * n * n * n, 0.);

  const sector& s10 = x.build(1, 0);
  const sector& s01 = x.build(0, 1);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q) {
      det dp(1, 2 * p), dq(1, 2 * q);
      double up = element(s10, s10.index.at(dp), s10.index.at(dq)) - (p == q ? I.ecore : 0.);
      dp[0] += 1; dq[0] += 1;
      double down = element(s01, s01.index.at(dp), s01.index.at(dq)) - (p == q ? I.ecore : 0.);
      require(up, down, tol, "h" + orbitals(p, q) + " differs between up and down "
              "electrons; FCIDUMP (restricted) needs a spin-independent Hamiltonian");
      I.H(p, q) = up;
    }
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < p; ++q)
      require(I.H(p, q), I.H(q, p), tol, "h" + orbitals(p, q) + " is not symmetric");

  // <p up, r down| H |q up, s down> with |p up, r down> = c+_{p up} c+_{r down}|0>
  const sector& s11 = x.build(1, 1);
  std::vector<std::vector<int> > sgn(n, std::vector<int>(n));
  std::vector<std::vector<std::size_t> > idx(n, std::vector<std::size_t>(n));
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t r = 0; r < n; ++r) {
      std::vector<std::pair<bool, int> > ops;
      ops.push_back(std::make_pair(true, int(2 * p)));
      ops.push_back(std::make_pair(true, int(2 * r + 1)));
      det d;
      int sign = 1;
      apply(ops, d, sign);
      sgn[p][r] = sign;
      idx[p][r] = s11.index.at(d);
    }
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q)
      for (std::size_t r = 0; r < n; ++r)
        for (std::size_t s = 0; s < n; ++s) {
          double v = sgn[p][r] * sgn[q][s] * element(s11, idx[p][r], idx[q][s]);
          if (p == q && r == s) v -= I.ecore;
          if (r == s) v -= I.H(p, q);
          if (p == q) v -= I.H(r, s);
          I.G(p, q, r, s) = v;
        }

  // FCIDUMP stores (pq|rs) with the 8-fold symmetry of real orbitals.
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q)
      for (std::size_t r = 0; r < n; ++r)
        for (std::size_t s = 0; s < n; ++s) {
          double v = I.G(p, q, r, s);
          if (std::abs(v - I.G(r, s, p, q)) > tol)
            require(v, I.G(r, s, p, q), tol, integral(p, q, r, s) + " changes when up and "
                    "down are swapped; FCIDUMP needs a spin-independent interaction");
          if (std::abs(v - I.G(q, p, r, s)) > tol || std::abs(v - I.G(p, q, s, r)) > tol)
            require(v, I.G(q, p, r, s) != v ? I.G(q, p, r, s) : I.G(p, q, s, r), tol,
                    integral(p, q, r, s) + " lacks the symmetry (pq|rs) = (qp|rs) = (pq|sr) of real "
                    "orbitals that FCIDUMP assumes");
        }
  return I;
}

// The nonzero integrals, listed by the orbitals they annihilate, so that
// apply_integrals visits only the terms that act on a determinant.
struct terms {
  std::size_t n;
  double ecore;
  std::vector<std::vector<std::pair<int, double> > > one;   // q: (p, h_pq)
  // q*n+s: (p, r, (pq|rs)/2)
  std::vector<std::vector<std::pair<std::pair<int, int>, double> > > two;

  explicit terms(const integrals& I) : n(I.n), ecore(I.ecore), one(n), two(n * n)
  {
    for (std::size_t q = 0; q < n; ++q)
      for (std::size_t p = 0; p < n; ++p)
        if (I.H(p, q) != 0.)
          one[q].push_back(std::make_pair(int(p), I.H(p, q)));
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = 0; q < n; ++q)
        for (std::size_t r = 0; r < n; ++r)
          for (std::size_t s = 0; s < n; ++s)
            if (I.G(p, q, r, s) != 0.)
              two[q * n + s].push_back(std::make_pair(std::make_pair(int(p), int(r)),
                                                      0.5 * I.G(p, q, r, s)));
  }
};

// H|d> from the integrals, as {basis index: amplitude} in sector s.
inline void apply_integrals(const terms& T, const det& d, const sector& s,
                     std::map<std::size_t, double>& out)
{
  if (T.ecore != 0.) out[s.index.at(d)] += T.ecore;
  std::vector<std::pair<bool, int> > ops(2);
  for (std::size_t a = 0; a < d.size(); ++a) {
    int q = d[a] / 2, sp = d[a] % 2;
    for (std::size_t k = 0; k < T.one[q].size(); ++k) {
      ops[0] = std::make_pair(true, 2 * T.one[q][k].first + sp);
      ops[1] = std::make_pair(false, d[a]);
      det e = d; int sign = 1;
      if (apply(ops, e, sign)) out[s.index.at(e)] += sign * T.one[q][k].second;
    }
  }
  // 1/2 (pq|rs) c+_{p,sigma} c+_{r,tau} c_{s,tau} c_{q,sigma}
  ops.resize(4);
  for (std::size_t a = 0; a < d.size(); ++a)
    for (std::size_t b = 0; b < d.size(); ++b) {
      if (a == b) continue;
      int q = d[a] / 2, sig = d[a] % 2, s_ = d[b] / 2, tau = d[b] % 2;
      const std::vector<std::pair<std::pair<int, int>, double> >& t = T.two[q * T.n + s_];
      for (std::size_t k = 0; k < t.size(); ++k) {
        ops[0] = std::make_pair(true, 2 * t[k].first.first + sig);
        ops[1] = std::make_pair(true, 2 * t[k].first.second + tau);
        ops[2] = std::make_pair(false, d[b]);
        ops[3] = std::make_pair(false, d[a]);
        det e = d; int sign = 1;
        if (apply(ops, e, sign)) out[s.index.at(e)] += sign * t[k].second;
      }
    }
}

inline std::string show(const det& d)
{
  std::ostringstream o;
  o << "|";
  for (std::size_t k = 0; k < d.size(); ++k)
    o << (k ? " " : "") << d[k] / 2 + 1 << (d[k] % 2 ? "dn" : "up");
  return o.str() + ">";
}

// Compare ALPS's H with the integrals' H in every sector with at most
// max_electrons electrons. Returns the largest difference.
inline double verify(extractor& x, const integrals& I, int max_electrons, double tol)
{
  double worst = 0.;
  const int n = I.n;
  const terms T(I);
  for (int ne = 0; ne <= max_electrons; ++ne)
    for (int nup = std::max(0, ne - n); nup <= std::min(ne, n); ++nup) {
      const sector& s = x.build(nup, ne - nup);
      for (std::size_t j = 0; j < s.dets.size(); ++j) {
        std::map<std::size_t, double> col;
        apply_integrals(T, s.dets[j], s, col);
        // ALPS stores y[i] += H(i,j) x[j]; compare row j of ALPS's matrix
        // (its H acting from j) with the integrals acting on j. For a real
        // symmetric H the two conventions agree; a non-symmetric ALPS H shows
        // up as a difference here.
        std::map<std::size_t, double> alps = s.rows[j];
        for (std::map<std::size_t, double>::const_iterator it = col.begin(); it != col.end(); ++it)
          alps[it->first] -= it->second;
        for (std::map<std::size_t, double>::const_iterator it = alps.begin(); it != alps.end(); ++it) {
          worst = std::max(worst, std::abs(it->second));
          if (std::abs(it->second) > tol) {
            std::ostringstream o;
            o << "the model is not a spin-independent two-body Hamiltonian: in "
              << "sector (Nup,Ndown) = (" << nup << "," << ne - nup << ") the "
              << "element <" << show(s.dets[j]).substr(1) << "|H" << show(s.dets[it->first])
              << " differs by " << it->second << " from the extracted integrals "
              << "(e.g. a spin-dependent coupling or a three-body term)";
            throw std::runtime_error(o.str());
          }
        }
      }
    }
  return worst;
}

// The integrals go to file.tmp, which replaces file only once all of it is
// written, so a failed write (full disk, size limit) leaves no truncated file.
inline void write(const integrals& I, const std::string& file, int nelec, int ms2, double cutoff)
{
  const std::string tmp = file + ".tmp";
  std::ofstream out(tmp.c_str());
  if (!out)
    throw std::runtime_error("cannot write " + file);
  const std::size_t n = I.n;
  out << " &FCI NORB=" << n << ",NELEC=" << nelec << ",MS2=" << ms2 << ",\n  ORBSYM=";
  for (std::size_t p = 0; p < n; ++p) out << "1,";
  out << "\n  ISYM=1,\n &END\n";
  out << std::scientific << std::setprecision(16);
  // Unique (pq|rs): p >= q, r >= s, pair (p,q) >= pair (r,s).
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q <= p; ++q)
      for (std::size_t r = 0; r <= p; ++r)
        for (std::size_t s = 0; s <= (r == p ? q : r); ++s) {
          double v = I.G(p, q, r, s);
          if (std::abs(v) > cutoff)
            out << std::setw(24) << v << std::setw(5) << p + 1 << std::setw(5) << q + 1
                << std::setw(5) << r + 1 << std::setw(5) << s + 1 << "\n";
        }
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q <= p; ++q)
      if (std::abs(I.H(p, q)) > cutoff)
        out << std::setw(24) << I.H(p, q) << std::setw(5) << p + 1 << std::setw(5) << q + 1
            << std::setw(5) << 0 << std::setw(5) << 0 << "\n";
  out << std::setw(24) << I.ecore << std::setw(5) << 0 << std::setw(5) << 0
      << std::setw(5) << 0 << std::setw(5) << 0 << "\n";
  out.close();
  std::error_code ec;
  if (out)
    std::filesystem::rename(tmp, file, ec);
  if (!out || ec) {
    std::filesystem::remove(tmp, ec);
    throw std::runtime_error("cannot write " + file);
  }
}

inline int as_int(const alps::Parameters& p, const std::string& key)
{
  double v = alps::evaluate<double>(static_cast<std::string>(p[key]),
                                    alps::expression::ParameterEvaluator<double>(p));
  if (v != std::floor(v))
    throw std::runtime_error(key + " must be an integer");
  return int(v);
}

struct summary {
  std::size_t orbitals;
  int nelec, ms2;
  double ecore;
  int checked;    // sectors with up to this many electrons were compared
  double worst;   // largest |difference| between ALPS's H and the integrals
  bool complex_values;  // spin-orbital export only: some integral is complex
};

// Write the Hamiltonian described by p (LATTICE/GRAPH, MODEL, couplings,
// libraries) to file. NELEC and MS2 come from Nup_total and Ndown_total, or
// from the values of the BASIS's N and Sz constraints (N_total, Sz_total),
// or half filling if none is set. TOTAL_MOMENTUM is ignored: the file holds
// the real-space Hamiltonian. Throws std::runtime_error, without writing, if
// the model cannot be held by an FCIDUMP.
inline summary export_fcidump(const alps::Parameters& parms, const std::string& file,
                              int check = 4, double tol = 1e-10, double cutoff = 1e-14)
{
  alps::Parameters p(parms);
  if (p.defined("TOTAL_MOMENTUM"))
    p.erase("TOTAL_MOMENTUM");
  check = std::max(check, 2);
  // A diag task may fix one of them and scan the other's sectors.
  const bool up = p.defined("Nup_total"), down = p.defined("Ndown_total");
  if (up != down)
    std::cerr << "Note: only " << (up ? "Nup_total" : "Ndown_total")
              << " is set; NELEC and MS2 do not use it.\n";

  extractor x(p);
  integrals I = extract(x, tol);
  const int n = I.n;

  int nup, ndown;
  const std::map<std::string, double>& totals = x.totals();
  if (up && down) {
    nup = as_int(p, "Nup_total");
    ndown = as_int(p, "Ndown_total");
    if ((totals.count("N") && totals.at("N") != nup + ndown) ||
        (totals.count("Sz") && 2 * totals.at("Sz") != nup - ndown)) {
      std::ostringstream o;
      o << "Nup_total = " << nup << " and Ndown_total = " << ndown << " disagree with ";
      if (totals.count("N")) o << "N_total = " << totals.at("N") << (totals.count("Sz") ? " and " : "");
      if (totals.count("Sz")) o << "Sz_total = " << totals.at("Sz");
      throw std::runtime_error(o.str());
    }
  } else if (!totals.empty()) {
    double ne = totals.count("N") ? totals.at("N") : n;
    double ms2 = totals.count("Sz") ? 2 * totals.at("Sz") : std::fmod(ne, 2.);
    if (ne != std::floor(ne) || ms2 != std::floor(ms2) || std::fmod(ne + ms2, 2.) != 0.) {
      std::ostringstream o;
      o << "N = " << ne << " and Sz = " << ms2 / 2 << " do not give whole numbers of "
        << "up and down electrons";
      throw std::runtime_error(o.str());
    }
    nup = int(ne + ms2) / 2;
    ndown = int(ne - ms2) / 2;
    if (!totals.count("N") || !totals.count("Sz"))
      std::cerr << "Note: " << (totals.count("N") ? "Sz" : "N") << " not set; writing NELEC="
                << nup + ndown << ", MS2=" << nup - ndown << ".\n";
  } else {
    nup = (n + 1) / 2;
    ndown = n / 2;
    if (!up && !down)
      std::cerr << "Note: Nup_total/Ndown_total not set; writing half filling, NELEC="
                << n << ", MS2=" << nup - ndown << ".\n";
  }
  if (nup < 0 || ndown < 0 || nup > n || ndown > n) {
    std::ostringstream o;
    o << nup << " up and " << ndown << " down electrons do not fit in " << n << " orbitals";
    throw std::runtime_error(o.str());
  }

  summary s;
  s.checked = std::min(check, 2 * n);
  x.check_nsite(s.checked, tol);
  s.worst = verify(x, I, s.checked, tol);

  write(I, file, nup + ndown, nup - ndown, cutoff);
  s.orbitals = n;
  s.nelec = nup + ndown;
  s.ms2 = nup - ndown;
  s.ecore = I.ecore;
  s.complex_values = false;
  return s;
}


// ---------------------------------------------------------------------------
// Spin-orbital export
//
// For a Hamiltonian that need not be spin-independent or real,
//
//   H = E_core + sum_{PQ} h_PQ a+_P a_Q + 1/2 sum_{PQRS} g_PQRS a+_P a+_R a_S a_Q
//
// over the 2n spin orbitals P = 2*site + spin (up 0, down 1), the modes of
// det above. h is Hermitian and g complex in general. The integrals are read
// off ALPS's complex matrix in the sectors with N = 0, 1 and 2 electrons:
//
//   E_core = <0|H|0>,   h_PQ = <P|H|Q> - E_core delta_PQ,
//   W(PR,QS) = <PR|H|QS> - (E_core and h parts),   |PR> = a+_P a+_R|0>, P<R.
//
// The N = 2 sector fixes only the combination g_PQRS - g_PSRQ = W(PR,QS), and
// g_PQRS, g_RSPQ, -g_PSRQ and -g_RQPS are the same operator. The file holds
// each two-body term once, as g_PQRS = 2 W(PR,QS) with P < R and Q < S, and
// zero for the other orderings. A spin-independent interaction therefore
// appears in this form, not as (pq|rs) repeated over spins.
//
// The sectors are fixed by N_total alone when the BASIS can do that (e.g.
// "alternative fermion" with Nup_total, Ndown_total and Sz_total unset), as
// spin mixing needs. A BASIS that fixes Nup and Ndown (e.g. "fermion") is
// used through the (Nup,Ndown) blocks of each N; ALPS refuses to build a term
// that leaves them, so such a model has no spin mixing.
//
// The file is in the general-spin FCIDUMP layout of block2 (IGENERAL=1 and
// ITGENERAL=1): NORB is the number of spin orbitals, and the nonzero g_PQRS
// (P < R, Q < S) and h_PQ are listed, followed by E_core if it is nonzero.
// Without ITGENERAL, block2 folds h as h_PQ = h_QP, which breaks a complex
// Hermitian h. A line holds "re im p q r s" if its value is complex and
// "value p q r s" if it is real; block2 reads both in one file. A real or
// imaginary part of magnitude at most the cutoff is written as 0.
//
// A Hamiltonian that conserves Nup and Ndown separately (spin-dependent
// hopping phases or fields along z, but nothing that flips a spin) can be
// written instead in block2's unrestricted layout (IUHF=1, IGENERAL=1,
// ITGENERAL=1): NORB is the number of sites, and the file holds, each
// section ended by a line "0 0 0 0 0",
//
//   v^aa_ijkl, v^bb_ijkl   as g above, within one spin
//   v^ab_ijkl              H gets v^ab_ijkl a+_{i up} a+_{k dn} a_{l dn} a_{j up}
//   h^a_ij, h^b_ij         one-body terms within each spin
//
// and E_core last. A term that changes Nup is refused.

typedef std::complex<double> complex_type;
typedef Eigen::SparseMatrix<complex_type, Eigen::RowMajor, std::ptrdiff_t> complex_sparse_matrix;
typedef alps::hamiltonian_matrix<complex_sparse_matrix> complex_hamiltonian;

struct general_sector {
  std::vector<det> dets;
  std::map<det, std::size_t> index;
  // column[j][i] = <i|H|j>. ALPS's matrix holds M(j,i) = <i|H|j>:
  // SiteOperator::matrix stores op|j> = sum_i mat[j][i] |i>, and
  // hamiltonian_matrix adds it to row j. For a complex H, M is H*, not H.
  std::vector<std::map<std::size_t, complex_type> > column;
};

class general_extractor {
public:
  explicit general_extractor(const alps::Parameters& p) : parms_(p), n_(0), by_n_(false) {}

  // Choose how sectors are fixed: by N alone if the BASIS can, otherwise by
  // Nup and Ndown. The parameters that fix N, Sz, Nup and Ndown are unset.
  // Refuses a site basis without Nup and Ndown, a BASIS that fixes neither,
  // and one with other constraints.
  void check_constraints()
  {
    alps::Parameters p(parms_);
    p["N_total"] = 0;
    alps::model_helper<> m(p);
    alps::model_helper<>::basis_descriptor_type b = m.basis();
    alps::graph_helper<> g(p);
    std::size_t site = 0;
    for (alps::graph_helper<>::site_iterator it = g.sites().first; it != g.sites().second; ++it, ++site) {
      const alps::SiteBasisDescriptor<short>& sb = b.site_basis(g.site_type(*it));
      if (alps::get_quantumnumber_index("Nup", sb) == sb.size() ||
          alps::get_quantumnumber_index("Ndown", sb) == sb.size())
        throw std::runtime_error(not_fermion(site));
    }
    for (std::size_t k = 0; k < b.all_constraints().size(); ++k) {
      const std::string& q = b.all_constraints()[k].first;
      std::ostringstream v;
      v << b.all_constraints()[k].second;
      const std::string value = v.str();
      if (value == q + "_total" && parms_.defined(value))
        parms_.erase(value);
    }

    std::set<std::string> by_n = constrained(b, sector_parameters(0, 0, true));
    std::set<std::string> by_spin = constrained(b, sector_parameters(0, 0, false));
    if (by_n.size() == 1 && by_n.count("N"))
      by_n_ = true;
    else if (by_spin.size() == 2 && by_spin.count("Nup") && by_spin.count("Ndown"))
      by_n_ = false;
    else {
      std::set<std::string> other = by_n.count("N") ? by_n : by_spin;
      other.erase("N"); other.erase("Nup"); other.erase("Ndown");
      if (!other.empty())
        throw std::runtime_error(
            "the model's BASIS also constrains " + *other.begin() + " to a fixed value; "
            "spin-orbital FCIDUMP export needs every sector of N electrons");
      throw std::runtime_error(
          "the model's BASIS fixes neither N from N_total nor Nup and Ndown from "
          "Nup_total and Ndown_total (it needs <CONSTRAINT quantumnumber=\"N\" "
          "value=\"N_total\"/>, as BASIS \"alternative fermion\" has)");
    }
  }

  // ALPS's Hamiltonian with ne electrons. The sectors with at most two
  // electrons are built once; a larger one is valid until the next call.
  const general_sector& build(int ne)
  {
    if (ne > 2) {
      last_ = general_sector();
      last_ = make(ne);
      return last_;
    }
    std::map<int, general_sector>::iterator it = small_.find(ne);
    if (it == small_.end())
      it = small_.insert(std::make_pair(ne, make(ne))).first;
    return it->second;
  }

  std::size_t sites() const { return n_; }

  void check_nsite(int checked, double tol) const
  { check_nsite_terms<complex_hamiltonian>(sector_parameters(0, 0, by_n_), checked, tol); }

private:
  static std::set<std::string> constrained(alps::model_helper<>::basis_descriptor_type b,
                                           const alps::Parameters& p)
  {
    b.set_parameters(p);
    std::set<std::string> q;
    for (std::size_t k = 0; k < b.constraints().size(); ++k)
      q.insert(b.constraints()[k].first);
    return q;
  }

  // The sector with ne electrons: one ALPS sector if the BASIS fixes N,
  // otherwise its (Nup,Ndown) blocks side by side.
  general_sector make(int ne)
  {
    general_sector out;
    // (Nup,Ndown) blocks; with by_n_ only the total of the one pair counts.
    // n_ is known from the sector with no electrons, built first.
    std::vector<std::pair<int, int> > blocks;
    for (int nup = 0; nup <= ne; ++nup)
      if (by_n_ ? nup == 0 : (ne == 0 || (nup <= int(n_) && ne - nup <= int(n_))))
        blocks.push_back(std::make_pair(nup, ne - nup));
    std::size_t sites = 0;
    for (std::size_t k = 0; k < blocks.size(); ++k) {
      complex_hamiltonian h(sector_parameters(blocks[k].first, blocks[k].second, by_n_));
      const complex_hamiltonian::basis_states_type& states = h.states_vector();
      const alps::basis_states_descriptor<short>& basis = states.basis();
      sites = basis.size();
      const std::size_t offset = out.dets.size();
      for (std::size_t i = 0; i < states.size(); ++i) {
        det d = state_det(basis, states[i]);
        if (int(d.size()) != ne) {
          std::ostringstream o;
          o << "a state of the sector with " << ne << " electrons has " << d.size()
            << "; the model's BASIS does not fix N from N_total";
          throw std::runtime_error(o.str());
        }
        out.index[d] = out.dets.size();
        out.dets.push_back(d);
      }
      const complex_sparse_matrix& m = sector_matrix(h, by_n_);
      out.column.resize(out.dets.size());
      for (Eigen::Index r = 0; r < m.outerSize(); ++r)
        for (complex_sparse_matrix::InnerIterator c(m, r); c; ++c)
          if (c.value() != complex_type(0.))
            out.column[offset + r][offset + c.col()] = c.value();
    }
    n_ = sites;
    double expected = 1.;
    for (int j = 0; j < ne; ++j) expected = expected * (2 * n_ - j) / (j + 1);
    if (out.dets.size() != expected) {
      std::ostringstream o;
      o << "the sector with " << ne << " electrons has " << out.dets.size()
        << " states instead of " << expected << "; the model's BASIS restricts it "
        << "beyond " << (by_n_ ? "N_total" : "Nup_total and Ndown_total");
      throw std::runtime_error(o.str());
    }
    return out;
  }

  alps::Parameters sector_parameters(int nup, int ndown, bool by_n) const
  {
    alps::Parameters p(parms_);
    if (by_n) {
      p["N_total"] = nup + ndown;
      p["CONSERVED_QUANTUMNUMBERS"] = "N";
    } else {
      p["Nup_total"] = nup;
      p["Ndown_total"] = ndown;
      p["CONSERVED_QUANTUMNUMBERS"] = "Nup,Ndown";
    }
    return p;
  }

  alps::Parameters parms_;
  std::size_t n_;
  bool by_n_;
  std::map<int, general_sector> small_;
  general_sector last_;
};

inline complex_type element(const general_sector& s, std::size_t i, std::size_t j)
{
  std::map<std::size_t, complex_type>::const_iterator it = s.column[j].find(i);
  return it == s.column[j].end() ? complex_type(0.) : it->second;
}

struct general_integrals {
  std::size_t n;   // spin orbitals
  double ecore;
  std::vector<complex_type> h;   // n*n
  // n^4: W(PR,QS) at ((P*n+Q)*n+R)*n+S for P < R and Q < S, zero elsewhere;
  // the two-body part of H is sum W(PR,QS) a+_P a+_R a_S a_Q over those.
  std::vector<complex_type> g;
  complex_type& H(std::size_t p, std::size_t q) { return h[p * n + q]; }
  complex_type H(std::size_t p, std::size_t q) const { return h[p * n + q]; }
  complex_type& G(std::size_t p, std::size_t q, std::size_t r, std::size_t s)
  { return g[((p * n + q) * n + r) * n + s]; }
  complex_type G(std::size_t p, std::size_t q, std::size_t r, std::size_t s) const
  { return g[((p * n + q) * n + r) * n + s]; }
};

inline std::string spin_orbital(int p)
{
  std::ostringstream o;
  o << p / 2 + 1 << (p % 2 ? "dn" : "up");
  return o.str();
}

inline general_integrals extract_general(general_extractor& x, double tol)
{
  x.check_constraints();
  general_integrals I;
  const general_sector& s0 = x.build(0);
  I.n = 2 * x.sites();
  const std::size_t n = I.n;
  const complex_type e0 = element(s0, 0, 0);
  if (std::abs(e0.imag()) > tol) {
    std::ostringstream o;
    o << "<0|H|0> = " << e0 << " is not real; the Hamiltonian is not Hermitian";
    throw std::runtime_error(o.str());
  }
  I.ecore = e0.real();
  I.h.assign(n * n, 0.);
  I.g.assign(n * n * n * n, 0.);

  const general_sector& s1 = x.build(1);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q < n; ++q)
      I.H(p, q) = element(s1, s1.index.at(det(1, p)), s1.index.at(det(1, q))) -
                  (p == q ? I.ecore : 0.);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t q = 0; q <= p; ++q)
      if (std::abs(I.H(p, q) - std::conj(I.H(q, p))) > tol) {
        std::ostringstream o;
        o << std::setprecision(12) << "h(" << spin_orbital(p) << "," << spin_orbital(q)
          << ") = " << I.H(p, q) << " is not the conjugate of h(" << spin_orbital(q) << ","
          << spin_orbital(p) << ") = " << I.H(q, p) << "; the Hamiltonian is not Hermitian";
        throw std::runtime_error(o.str());
      }

  // |PR> = a+_P a+_R|0> with P < R is the determinant (P,R), sign +1.
  const general_sector& s2 = x.build(2);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t r = p + 1; r < n; ++r) {
      det bra; bra.push_back(p); bra.push_back(r);
      const std::size_t i = s2.index.at(bra);
      for (std::size_t q = 0; q < n; ++q)
        for (std::size_t s = q + 1; s < n; ++s) {
          det ket; ket.push_back(q); ket.push_back(s);
          complex_type w = element(s2, i, s2.index.at(ket));
          if (p == q && r == s) w -= I.ecore;
          if (r == s) w -= I.H(p, q);
          if (p == q) w -= I.H(r, s);
          if (p == s) w += I.H(r, q);
          if (r == q) w += I.H(p, s);
          I.G(p, q, r, s) = w;
        }
    }
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t r = p + 1; r < n; ++r)
      for (std::size_t q = 0; q < n; ++q)
        for (std::size_t s = q + 1; s < n; ++s)
          if (std::abs(I.G(p, q, r, s) - std::conj(I.G(q, p, s, r))) > tol) {
            std::ostringstream o;
            o << std::setprecision(12) << "the two-body element <" << spin_orbital(p) << ","
              << spin_orbital(r) << "|H|" << spin_orbital(q) << "," << spin_orbital(s) << "> = "
              << I.G(p, q, r, s) << " is not the conjugate of <" << spin_orbital(q) << ","
              << spin_orbital(s) << "|H|" << spin_orbital(p) << "," << spin_orbital(r) << "> = "
              << I.G(q, p, s, r) << "; the Hamiltonian is not Hermitian";
            throw std::runtime_error(o.str());
          }
  return I;
}

// One line of an FCIDUMP: a value and four indices, 1-based, 0 for none.
struct fcidump_line {
  complex_type v;
  int p, q, r, s;
};

// Append the line unless its value is 0 once parts of magnitude at most
// cutoff are set to 0.
inline void add_line(std::vector<fcidump_line>& lines, complex_type v, double cutoff,
                     int p, int q, int r, int s)
{
  v = complex_type(std::abs(v.real()) > cutoff ? v.real() : 0.,
                   std::abs(v.imag()) > cutoff ? v.imag() : 0.);
  if (v != complex_type(0.)) {
    fcidump_line l = {v, p, q, r, s};
    lines.push_back(l);
  }
}

// The lines of the general-spin layout (see "Spin-orbital export").
inline std::vector<fcidump_line> general_lines(const general_integrals& I, double cutoff)
{
  std::vector<fcidump_line> lines;
  const int n = I.n;
  for (int p = 0; p < n; ++p)
    for (int q = 0; q < n; ++q)
      for (int r = p + 1; r < n; ++r)
        for (int s = q + 1; s < n; ++s)
          add_line(lines, 2. * I.G(p, q, r, s), cutoff, p + 1, q + 1, r + 1, s + 1);
  for (int p = 0; p < n; ++p)
    for (int q = 0; q < n; ++q)
      add_line(lines, I.H(p, q), cutoff, p + 1, q + 1, 0, 0);
  add_line(lines, I.ecore, cutoff, 0, 0, 0, 0);
  return lines;
}

// The lines of the unrestricted layout (see "Spin-orbital export"). Refuses
// a term larger than tol that changes Nup.
inline std::vector<fcidump_line> unrestricted_lines(const general_integrals& I, double cutoff,
                                                    double tol)
{
  const int n = I.n;
  for (int p = 0; p < n; ++p)
    for (int q = 0; q < n; ++q)
      if (p % 2 != q % 2 && std::abs(I.H(p, q)) > tol) {
        std::ostringstream o;
        o << std::setprecision(12) << "h(" << spin_orbital(p) << "," << spin_orbital(q)
          << ") = " << I.H(p, q) << " flips a spin; an unrestricted FCIDUMP needs a "
          << "Hamiltonian that conserves Nup and Ndown (use --general)";
        throw std::runtime_error(o.str());
      }
  for (int p = 0; p < n; ++p)
    for (int q = 0; q < n; ++q)
      for (int r = p + 1; r < n; ++r)
        for (int s = q + 1; s < n; ++s)
          if ((p % 2) + (r % 2) != (q % 2) + (s % 2) && std::abs(I.G(p, q, r, s)) > tol) {
            std::ostringstream o;
            o << std::setprecision(12) << "the two-body element <" << spin_orbital(p) << ","
              << spin_orbital(r) << "|H|" << spin_orbital(q) << "," << spin_orbital(s)
              << "> = " << I.G(p, q, r, s) << " changes Nup; an unrestricted FCIDUMP needs a "
              << "Hamiltonian that conserves Nup and Ndown (use --general)";
            throw std::runtime_error(o.str());
          }

  std::vector<fcidump_line> lines;
  const fcidump_line end = {0., 0, 0, 0, 0};
  // v^aa, then v^bb: all four orbitals up (spin 0), then all down.
  for (int spin = 0; spin < 2; ++spin) {
    for (int p = spin; p < n; p += 2)
      for (int q = spin; q < n; q += 2)
        for (int r = p + 2; r < n; r += 2)
          for (int s = q + 2; s < n; s += 2)
            add_line(lines, 2. * I.G(p, q, r, s), cutoff, p / 2 + 1, q / 2 + 1, r / 2 + 1,
                     s / 2 + 1);
    lines.push_back(end);
  }
  // v^ab: W(PR,QS) a+_P a+_R a_S a_Q with one up and one down orbital in
  // {P,R} and in {Q,S}, reordered to a+_{i up} a+_{k dn} a_{l dn} a_{j up}.
  for (int p = 0; p < n; ++p)
    for (int q = 0; q < n; ++q)
      for (int r = p + 1; r < n; ++r)
        for (int s = q + 1; s < n; ++s) {
          if (p % 2 == r % 2 || q % 2 == s % 2) continue;
          const int i = p % 2 ? r : p, k = p % 2 ? p : r;   // created: up, down
          const int j = q % 2 ? s : q, l = q % 2 ? q : s;   // annihilated: up, down
          const double sign = (p % 2 ? -1. : 1.) * (s % 2 ? 1. : -1.);
          add_line(lines, sign * I.G(p, q, r, s), cutoff, i / 2 + 1, j / 2 + 1, k / 2 + 1,
                   l / 2 + 1);
        }
  lines.push_back(end);
  for (int spin = 0; spin < 2; ++spin) {
    for (int p = spin; p < n; p += 2)
      for (int q = spin; q < n; q += 2)
        add_line(lines, I.H(p, q), cutoff, p / 2 + 1, q / 2 + 1, 0, 0);
    lines.push_back(end);
  }
  // The layout always ends with E_core.
  fcidump_line ecore = {std::abs(I.ecore) > cutoff ? I.ecore : 0., 0, 0, 0, 0};
  lines.push_back(ecore);
  return lines;
}

// The operator the lines describe, as block2 reads them, listed by the
// orbitals each term annihilates. n is the number of spin orbitals.
struct general_terms {
  std::size_t n;
  double ecore;
  std::vector<std::vector<std::pair<int, complex_type> > > one;   // Q: (P, h_PQ)
  // Q*n+S: (P, R, c) for c a+_P a+_R a_S a_Q
  std::vector<std::vector<std::pair<std::pair<int, int>, complex_type> > > two;

  general_terms(const std::vector<fcidump_line>& lines, std::size_t orbitals, bool unrestricted)
    : n(orbitals), ecore(0.), one(n), two(n * n)
  {
    int section = 0;   // unrestricted: aa, bb, ab, a, b, then E_core
    for (std::size_t k = 0; k < lines.size(); ++k) {
      const fcidump_line& l = lines[k];
      if (l.p == 0) {
        if (unrestricted && section < 5) ++section;
        else ecore += l.v.real();
        continue;
      }
      if (!unrestricted) {
        if (l.r) two_body(l.p - 1, l.q - 1, l.r - 1, l.s - 1, 0.5 * l.v);
        else one[l.q - 1].push_back(std::make_pair(l.p - 1, l.v));
        continue;
      }
      const int i = 2 * (l.p - 1), j = 2 * (l.q - 1), a = 2 * (l.r - 1), b = 2 * (l.s - 1);
      switch (section) {
        case 0: two_body(i, j, a, b, 0.5 * l.v); break;
        case 1: two_body(i + 1, j + 1, a + 1, b + 1, 0.5 * l.v); break;
        case 2: two_body(i, j, a + 1, b + 1, l.v); break;
        case 3: one[j].push_back(std::make_pair(i, l.v)); break;
        case 4: one[j + 1].push_back(std::make_pair(i + 1, l.v)); break;
      }
    }
  }

private:
  void two_body(int p, int q, int r, int s, complex_type c)
  {
    two[q * n + s].push_back(std::make_pair(std::make_pair(p, r), c));
  }
};

// H|d> from the terms, as {basis index: amplitude} in sector s.
inline void apply_integrals(const general_terms& T, const det& d, const general_sector& s,
                            std::map<std::size_t, complex_type>& out)
{
  if (T.ecore != 0.) out[s.index.at(d)] += T.ecore;
  std::vector<std::pair<bool, int> > ops(2);
  for (std::size_t a = 0; a < d.size(); ++a)
    for (std::size_t k = 0; k < T.one[d[a]].size(); ++k) {
      ops[0] = std::make_pair(true, T.one[d[a]][k].first);
      ops[1] = std::make_pair(false, d[a]);
      det e = d; int sign = 1;
      if (apply(ops, e, sign)) out[s.index.at(e)] += double(sign) * T.one[d[a]][k].second;
    }
  // c a+_P a+_R a_S a_Q, for every ordered pair (Q,S) of occupied orbitals
  ops.resize(4);
  for (std::size_t a = 0; a < d.size(); ++a)
    for (std::size_t b = 0; b < d.size(); ++b) {
      if (a == b) continue;
      const std::vector<std::pair<std::pair<int, int>, complex_type> >& t = T.two[d[a] * T.n + d[b]];
      for (std::size_t k = 0; k < t.size(); ++k) {
        ops[0] = std::make_pair(true, t[k].first.first);
        ops[1] = std::make_pair(true, t[k].first.second);
        ops[2] = std::make_pair(false, d[b]);
        ops[3] = std::make_pair(false, d[a]);
        det e = d; int sign = 1;
        if (apply(ops, e, sign)) out[s.index.at(e)] += double(sign) * t[k].second;
      }
    }
}

// Compare ALPS's H with the H of the file's lines in every sector with at
// most max_electrons electrons. Returns the largest difference.
inline double verify(general_extractor& x, const general_terms& T, int max_electrons, double tol)
{
  double worst = 0.;
  for (int ne = 0; ne <= max_electrons; ++ne) {
    const general_sector& s = x.build(ne);
    for (std::size_t j = 0; j < s.dets.size(); ++j) {
      std::map<std::size_t, complex_type> col;
      apply_integrals(T, s.dets[j], s, col);
      std::map<std::size_t, complex_type> alps = s.column[j];
      for (std::map<std::size_t, complex_type>::const_iterator it = col.begin(); it != col.end(); ++it)
        alps[it->first] -= it->second;
      for (std::map<std::size_t, complex_type>::const_iterator it = alps.begin(); it != alps.end(); ++it) {
        worst = std::max(worst, std::abs(it->second));
        if (std::abs(it->second) > tol) {
          std::ostringstream o;
          o << "the model is not a two-body Hamiltonian: with " << ne << " electrons the "
            << "element <" << show(s.dets[it->first]).substr(1) << "|H" << show(s.dets[j])
            << " differs by " << it->second << " from the extracted integrals "
            << "(e.g. a three-body term)";
          throw std::runtime_error(o.str());
        }
      }
    }
  }
  return worst;
}

inline void write_line(std::ostream& out, const fcidump_line& l)
{
  out << std::setw(24) << l.v.real() + 0.;   // + 0. writes -0 as 0
  if (l.v.imag() != 0.)
    out << std::setw(24) << l.v.imag();
  out << std::setw(5) << l.p << std::setw(5) << l.q << std::setw(5) << l.r << std::setw(5) << l.s
      << "\n";
}

// As write, in block2's general-spin or unrestricted layout (see
// "Spin-orbital export"); norb is NORB.
inline void write(const std::vector<fcidump_line>& lines, const std::string& file, int norb,
                  int nelec, int ms2, bool unrestricted)
{
  const std::string tmp = file + ".tmp";
  std::ofstream out(tmp.c_str());
  if (!out)
    throw std::runtime_error("cannot write " + file);
  out << " &FCI NORB=" << norb << ",NELEC=" << nelec << ",MS2=" << ms2 << ",\n  ORBSYM=";
  for (int p = 0; p < norb; ++p) out << "1,";
  out << "\n  ISYM=1,\n" << (unrestricted ? "  IUHF=1,\n" : "")
      << "  IGENERAL=1,\n  ITGENERAL=1,\n &END\n";
  out << std::scientific << std::setprecision(16);
  for (std::size_t k = 0; k < lines.size(); ++k)
    write_line(out, lines[k]);
  out.close();
  std::error_code ec;
  if (out)
    std::filesystem::rename(tmp, file, ec);
  if (!out || ec) {
    std::filesystem::remove(tmp, ec);
    throw std::runtime_error("cannot write " + file);
  }
}

// As export_fcidump, over spin orbitals (see "Spin-orbital export"), or with
// unrestricted over sites in the unrestricted layout. NELEC comes from
// N_total, or Nup_total + Ndown_total, or half filling; MS2 from Sz_total or
// Nup_total - Ndown_total if set (the general-spin file's H need not conserve
// it), otherwise NELEC mod 2.
inline summary export_general_fcidump(const alps::Parameters& parms, const std::string& file,
                                      int check = 4, double tol = 1e-10, double cutoff = 1e-14,
                                      bool unrestricted = false)
{
  alps::Parameters p(parms);
  if (p.defined("TOTAL_MOMENTUM"))
    p.erase("TOTAL_MOMENTUM");
  check = std::max(check, 2);
  std::map<std::string, double> given;
  const char* counts[] = {"N", "Nup", "Ndown"};
  for (std::size_t k = 0; k < 3; ++k)
    if (p.defined(std::string(counts[k]) + "_total"))
      given[counts[k]] = as_int(p, std::string(counts[k]) + "_total");
  if (given.count("Nup") != given.count("Ndown"))
    throw std::runtime_error(given.count("Nup")
        ? "Nup_total is set without Ndown_total; set both, or neither"
        : "Ndown_total is set without Nup_total; set both, or neither");
  if (p.defined("Sz_total"))
    given["Sz"] = alps::evaluate<double>(static_cast<std::string>(p["Sz_total"]),
                                         alps::expression::ParameterEvaluator<double>(p));

  general_extractor x(p);
  general_integrals I = extract_general(x, tol);
  const int n = I.n;

  int nelec;
  if (given.count("N"))
    nelec = int(given["N"]);
  else if (given.count("Nup") && given.count("Ndown"))
    nelec = int(given["Nup"] + given["Ndown"]);
  else {
    nelec = n / 2;
    std::cerr << "Note: N_total not set; writing half filling, NELEC=" << nelec << ".\n";
  }
  if (given.count("Nup") && given.count("Ndown") &&
      ((given.count("N") && given["N"] != given["Nup"] + given["Ndown"]) ||
       (given.count("Sz") && 2 * given["Sz"] != given["Nup"] - given["Ndown"]))) {
    std::ostringstream o;
    o << "Nup_total = " << given["Nup"] << " and Ndown_total = " << given["Ndown"] << " disagree with ";
    if (given.count("N")) o << "N_total = " << given["N"] << (given.count("Sz") ? " and " : "");
    if (given.count("Sz")) o << "Sz_total = " << given["Sz"];
    throw std::runtime_error(o.str());
  }
  double twice_sz = given.count("Sz") ? 2 * given["Sz"]
                  : given.count("Nup") && given.count("Ndown") ? given["Nup"] - given["Ndown"]
                  : nelec % 2;
  if (twice_sz != std::floor(twice_sz) || std::fmod(nelec + twice_sz, 2.) != 0.) {
    std::ostringstream o;
    o << "N = " << nelec << " and Sz = " << twice_sz / 2 << " do not give whole numbers of "
      << "up and down electrons";
    throw std::runtime_error(o.str());
  }
  if (nelec < 0 || nelec > n) {
    std::ostringstream o;
    o << nelec << " electrons do not fit in " << n << " spin orbitals";
    throw std::runtime_error(o.str());
  }
  const double nup = (nelec + twice_sz) / 2, ndown = (nelec - twice_sz) / 2;
  if (nup < 0 || ndown < 0 || nup > n / 2 || ndown > n / 2) {
    std::ostringstream o;
    o << nup << " up and " << ndown << " down electrons do not fit on " << n / 2 << " sites";
    throw std::runtime_error(o.str());
  }

  const std::vector<fcidump_line> lines =
      unrestricted ? unrestricted_lines(I, cutoff, tol) : general_lines(I, cutoff);
  summary s;
  s.checked = std::min(check, n);
  x.check_nsite(s.checked, tol);
  s.worst = verify(x, general_terms(lines, n, unrestricted), s.checked, tol);
  s.complex_values = false;
  for (std::size_t k = 0; k < lines.size(); ++k)
    if (lines[k].v.imag() != 0.) s.complex_values = true;
  s.orbitals = unrestricted ? n / 2 : n;
  write(lines, file, s.orbitals, nelec, int(twice_sz), unrestricted);
  s.nelec = nelec;
  s.ms2 = int(twice_sz);
  s.ecore = I.ecore;
  return s;
}

}  // namespace fcidump
}  // namespace alps

#endif  // ALPS_MODEL_FCIDUMP_HPP
