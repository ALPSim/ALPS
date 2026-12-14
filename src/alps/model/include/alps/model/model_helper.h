/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1994-2005 by Matthias Troyer <troyer@itp.phys.ethz.ch>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#ifndef ALPS_MODEL_MODEL_HELPER_H
#define ALPS_MODEL_MODEL_HELPER_H

#include <alps/model/modellibrary.h>
#include <alps/lattice/graph_helper.h>
#include <stdexcept>

namespace alps {

// A model with <NSITETERM>s on a lattice without <NSITE> groups: the n-site
// terms would have nowhere to act and be left out of the Hamiltonian.
inline void refuse_nsite_terms_without_groups()
{
  throw std::runtime_error(
    "The model has <NSITETERM>s (n-site terms), but the lattice defines no <NSITE> groups, "
    "so they would be left out. Use a lattice whose unit cell defines <NSITE> groups.");
}

template <class I=short>
class model_helper
{
public:  

  typedef BasisDescriptor<I> basis_descriptor_type;
  typedef SiteBasisDescriptor<I> site_basis_descriptor_type;
  typedef half_integer<I> half_integer_type;
  typedef QuantumNumberDescriptor<I> quantum_number_type;
  
  model_helper(alps::Parameters const& p, bool issymbolic=false)
   : model_library_(p), 
     parms_(p) 
  {
    model_ = model_library_.get_hamiltonian(p,issymbolic);
  }

  // allow_nsite_terms: only codes that apply n-site <NSITETERM>s
  // (hamiltonian_matrix, i.e. exact diagonalization, and dmrg) pass true. Everyone else
  // builds the Hamiltonian from site and bond terms and would silently drop
  // them, so a model with n-site terms is refused. On a lattice without
  // n-site groups the terms have nowhere to act, so every code refuses them.
  template <class G>
  model_helper(alps::graph_helper<G> const& g, alps::Parameters const& p, bool issymbolic=false,
               bool allow_nsite_terms=false)
   : model_library_(p), 
     parms_(p) 
  {
    model_ = model_library_.get_hamiltonian(g,p,issymbolic);
    if (!allow_nsite_terms && model_.has_nsite_terms())
      boost::throw_exception(std::runtime_error(
        "The model has <NSITETERM>s (n-site terms), "
        "but this application supports only site and bond terms. "
        "n-site terms are currently supported by exact diagonalization (fulldiag, sparsediag) and dmrg."));
    if (model_.has_nsite_terms() && !g.defines_nsite_groups())
      refuse_nsite_terms_without_groups();
    // An open lattice too small for its groups has none left: nothing is dropped.
    bool dropped = model_.has_nsite_terms() && !g.nsite_groups().empty();
    for (nsite_group const& q : g.nsite_groups())
      dropped = dropped && model_.nsite_term(q.type).term().empty();
    if (dropped)
      throw std::runtime_error(
        "The model has <NSITETERM>s (n-site terms), but their types match no <NSITE> group of the "
        "lattice, so they would be left out. Give the <NSITETERM> the type of the <NSITE> groups.");
  }

  const ModelLibrary& model_library() const { return model_library_; }  
  HamiltonianDescriptor<I>& model() { return model_;}
  const HamiltonianDescriptor<I>& model() const { return model_;}
  basis_descriptor_type& basis() { return model().basis();}
  const basis_descriptor_type& basis() const { return model().basis();}
  const site_basis_descriptor_type& site_basis(int type=0) const { return basis().site_basis(type);}
  SiteOperator site_term(int type=0) const { return model().site_term(type);}
  BondOperator bond_term(int type=0) const { return model().bond_term(type);};
  
  bool has_site_operator(const std::string& name) const { return model_library_.has_site_operator(name);}
  bool has_bond_operator(const std::string& name) const { return model_library_.has_bond_operator(name);}
  bool has_global_operator(const std::string& name) const { return model_library_.has_global_operator(name);}
  bool has_operator(const std::string& name) const { return model_library_.has_operator(name);}
  SiteOperator get_site_operator(const std::string& name,const Parameters& p) const { return model_library_.get_site_operator(name,p);}
  BondOperator get_bond_operator(const std::string& name,const Parameters& p) const { return model_library_.get_bond_operator(name,p);}
  SiteOperator get_site_operator(const std::string& name) const { return model_library_.get_site_operator(name,parms_);}
  BondOperator get_bond_operator(const std::string& name) const { return model_library_.get_bond_operator(name,parms_);}
  GlobalOperator get_global_operator(const std::string& name) const { return model_library_.get_global_operator(name,parms_);}
  
  template <class OP>
  void substitute_operators(OP& op, const Parameters& p) const { op.substitute_operators(model_library_,p);}

  std::set<std::string> quantum_numbers(int type=0)
  {
    std::set<std::string> qns;
    site_basis_descriptor_type b = this->site_basis(type);
    for (int i=0;i<b.size();++i)
      qns.insert(b[i].name());
    return qns;
  }
  
private:
   ModelLibrary model_library_;
   HamiltonianDescriptor<I> model_;
   Parameters parms_;
};

} // end namespace

#endif
