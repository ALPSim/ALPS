/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1994-2006 by Matthias Troyer <troyer@comp-phys.org>,
*                            Andreas Honecker <ahoneck@uni-goettingen.de>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include <alps/model/hamiltonian_matrix.hpp>
#include <alps/model/fcidump.hpp>
#include <alps/lattice.h>
#include <alps/scheduler/diag.hpp>
#include <boost/tuple/tuple.hpp>
#include <boost/tuple/tuple_comparison.hpp>
#include <boost/tokenizer.hpp>
#include <filesystem>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

// The FCIDUMP files claimed by the tasks of this job, with the claiming task
// and its file. The master constructs every task before running any, so two
// tasks that would write the same FCIDUMP meet here.
inline std::map<std::string, std::pair<const void*, std::string> >& fcidump_claims()
{
  static std::map<std::string, std::pair<const void*, std::string> > claims;
  return claims;
}


template <class T, class M>
class DiagMatrix : public alps::scheduler::DiagTask<T>, public alps::hamiltonian_matrix<M>
{
public:
  typedef T value_type;
  typedef alps::model_helper<>::half_integer_type half_integer_type;
  typedef typename alps::hamiltonian_matrix<M>::vector_type vector_type;
  typedef typename alps::hamiltonian_matrix<M>::basis_descriptor_type basis_descriptor_type;
  typedef typename alps::hamiltonian_matrix<M>::site_iterator site_iterator;
  typedef typename alps::hamiltonian_matrix<M>::site_descriptor site_descriptor;
  typedef typename alps::hamiltonian_matrix<M>::bond_iterator bond_iterator;

  typedef typename alps::scheduler::DiagTask<T>::operator_matrix_type operator_matrix_type;

  DiagMatrix (const alps::ProcessList& , const std::filesystem::path&,bool delay_construct=false,
              void (*define_parameters)(alps::params&) = &DiagMatrix::define_parameters,
              const alps::params* settings = 0);
  ~DiagMatrix();

  /// Defines the parameters sparsediag and fulldiag read, with their defaults
  static void define_parameters(alps::params& parameters);
  /// Whether a task with these parameters is diagonalized as a complex matrix
  /** @param is_graph whether GRAPH or LATTICE names a graph, which is never complex by default */
  static bool use_complex(const alps::params& parameters, bool is_graph);

  void dostep();

  void perform_measurements();
  
  std::size_t dimension() const { return this->alps::hamiltonian_matrix<M>::dimension();}
  
private:
  typedef std::pair<std::string,std::string> string_pair;
  // sector totals: as wide as the basis constraints
  typedef typename basis_descriptor_type::total_type total_type;
  typedef std::pair<total_type,total_type> half_integer_pair;
  typedef boost::tuple<total_type,total_type,total_type> half_integer_tuple;
  typedef std::vector<std::pair<string_pair,half_integer_tuple> > QNRangeType;

  void build_subspaces(const std::string&);
  
  virtual void do_subspace() =0;
  
  virtual std::vector<value_type> calculate(operator_matrix_type const&) const =0;
  
  template <class Op> 
  std::vector<value_type> calculate(Op const& op) const;
  
  template <class Op, class D> 
  std::vector<value_type> calculate(Op const& op, D const&) const;
  
  template <class Op, class D> 
  std::vector<value_type> calculate(Op const& op, std::pair<D,D>  const&) const;
  
  void print() const;
  virtual void print_eigenvectors(std::ostream& os) const=0;
  void save_eigenvectors();
  // append the eigenvectors of the current sector, one after the other
  virtual void append_eigenvectors(std::vector<value_type>& v) const=0;

  std::vector<unsigned int> multiplicities_;    
  QNRangeType ranges_;
  std::string fcidump_;   // FCIDUMP file this task claimed, as an absolute path
};


template <class T, class M>
DiagMatrix<T,M>::DiagMatrix(const alps::ProcessList& where , const std::filesystem::path& p, bool delay_construct,
                            void (*define_parameters)(alps::params&), const alps::params* settings)
    : alps::scheduler::DiagTask<T>(where,p,delay_construct,define_parameters,settings)
    , alps::hamiltonian_matrix<M>(this->get_parameters())
{ 
  if (this->calc_averages())
    multiplicities_ = this->distance_multiplicities();
  if (this->alps::scheduler::Task::parms.defined("FCIDUMP")) {
    std::string file = std::filesystem::absolute(
        static_cast<std::string>(this->alps::scheduler::Task::parms["FCIDUMP"])).lexically_normal().string();
    std::map<std::string, std::pair<const void*, std::string> >::const_iterator
        it = fcidump_claims().find(file);
    // not a runtime_error: MasterScheduler takes that for a missing task
    // file, skips the task and still succeeds
    if (it != fcidump_claims().end() && it->second.first != this)
      throw std::invalid_argument(
          "FCIDUMP: " + file + " is also the FCIDUMP of " + it->second.second +
          "; give each task its own FCIDUMP");
    fcidump_claims()[file] = std::make_pair(static_cast<const void*>(this),
                                            this->infilename.string());
    fcidump_ = file;
  }
}

template <class T, class M>
DiagMatrix<T,M>::~DiagMatrix()
{
  std::map<std::string, std::pair<const void*, std::string> >::iterator
      it = fcidump_claims().find(fcidump_);
  if (it != fcidump_claims().end() && it->second.first == this)
    fcidump_claims().erase(it);
}

template <class T, class M>
void DiagMatrix<T,M>::define_parameters(alps::params& parameters)
{
  alps::scheduler::DiagTask<T>::define_parameters(parameters);
  parameters.define<std::string>("CONSERVED_QUANTUMNUMBERS", "", "quantum numbers whose sectors are diagonalized separately")
            .define<bool>("TRANSLATION_SYMMETRY", true, "diagonalize each momentum sector separately");
  // without COMPLEX, use_complex() decides. TOTAL_MOMENTUM is read by the
  // model library; here only whether it is supplied matters.
  if (parameters.supplied("COMPLEX"))
    parameters.define<bool>("COMPLEX", "diagonalize a complex matrix");
}

template <class T, class M>
bool DiagMatrix<T,M>::use_complex(const alps::params& parameters, bool is_graph)
{
  if (parameters.exists("COMPLEX"))
    return parameters["COMPLEX"].as<bool>();
  return !is_graph && (parameters["TRANSLATION_SYMMETRY"].as<bool>() || parameters.supplied("TOTAL_MOMENTUM"));
}

template <class T, class M>
void DiagMatrix<T,M>::dostep() 
{
  if (this->finished()) 
    return;
  // FCIDUMP="file": also write the Hamiltonian as FCIDUMP integrals
  if (this->alps::scheduler::Task::parms.defined("FCIDUMP")) {
    const alps::Parameters& p = this->alps::scheduler::Task::parms;
    std::string file = p["FCIDUMP"];
    try {
      alps::fcidump::summary s = alps::fcidump::export_fcidump(p, file);
      std::cerr << "Wrote FCIDUMP " << file << ": " << s.orbitals << " orbitals, NELEC="
                << s.nelec << ", MS2=" << s.ms2 << "; checked up to " << s.checked
                << " electrons, max |difference| " << s.worst << "\n";
    } catch (std::exception& e) {
      throw std::runtime_error("FCIDUMP: " + std::string(e.what()));
    }
  }
  build_subspaces(this->settings()["CONSERVED_QUANTUMNUMBERS"].template as<std::string>());
  std::vector<total_type> indices(ranges_.size());
  std::vector<std::string> momenta;
  if (this->settings()["TRANSLATION_SYMMETRY"].template as<bool>()) {
    std::vector<vector_type> k = this->translation_momenta();
    for (typename std::vector<vector_type>::const_iterator it=k.begin();it!=k.end();++it)
      momenta.push_back(alps::write_vector(*it));
  }
  unsigned ik=0;
  bool warned_local = false;
  bool loop_momenta = ! this->settings().supplied("TOTAL_MOMENTUM");    // Loop over momenta ?
  bool done;
  do { 
    // set QN
    std::vector<std::pair<std::string,std::string> > qns;
    for (unsigned i=0;i<indices.size();++i) {
      this->alps::scheduler::Task::parms[ranges_[i].first.second]=boost::get<0>(ranges_[i].second)+indices[i];
      qns.push_back(std::make_pair(
        ranges_[i].first.first,
        boost::lexical_cast<std::string>(boost::get<0>(ranges_[i].second)+indices[i])));
    }

    if (loop_momenta && ik<momenta.size())
      this->alps::scheduler::Task::parms["TOTAL_MOMENTUM"]=momenta[ik];
    if (this->alps::scheduler::Task::parms.defined("TOTAL_MOMENTUM") && loop_momenta)
      qns.push_back(std::make_pair(std::string("TOTAL_MOMENTUM"),momenta[ik]));
    this->set_parameters(this->alps::scheduler::Task::parms);
    // check before the first sector is diagonalized
    if (this->save_vectors() && this->uses_translation_invariance())
      throw std::runtime_error("SAVE_EIGENVECTORS does not support momentum sectors: "
        "set TRANSLATION_SYMMETRY=false or use an open lattice");
    if (!warned_local && !this->local_expressions.empty() && this->uses_translation_invariance()) {
      std::cerr << "Warning: MEASURE_LOCAL is not evaluated in momentum sectors; "
                   "set TRANSLATION_SYMMETRY=false to measure it\n";
      warned_local = true;
    }
    if (this->dimension()) {
      this->quantumnumbervalues_.push_back(qns);
      // every quantum number fixed in this sector, looped or set by the user
      std::vector<std::pair<std::string,double> > labels;
      alps::Parameters const& p = this->alps::scheduler::Task::parms;
      for (unsigned i=0;i<this->basis().all_constraints().size();++i)
        if (this->basis().all_constraints()[i].second.can_evaluate(p))
          // rounded to a half-integer as for the basis itself
          labels.push_back(std::make_pair(this->basis().all_constraints()[i].first,
            total_type(alps::evaluate<double>(this->basis().all_constraints()[i].second, p)).to_double()));
      this->sector_labels_.push_back(labels);
      // get spectrum
      do_subspace();
    }
    
    // increment indices
    int j=0;
    ++ik;
    if (ik>=momenta.size() || (! loop_momenta)) {
      ik=0;
      while (j!=indices.size()) {
        indices[j] += boost::get<2>(ranges_[j].second);
        if (boost::get<0>(ranges_[j].second)+indices[j]<=boost::get<1>(ranges_[j].second))
          break;
        indices[j]=0;
        ++j;
      }
    }
    done = (indices.size()==0 ? ik==0 : j==indices.size());
  } while (!done);
  // the loop set the sector parameters; the user did not, so do not store
  // the last sector's values as if they applied to the whole run
  for (unsigned i=0;i<ranges_.size();++i)
    this->alps::scheduler::Task::parms.erase(ranges_[i].first.second);
  if (loop_momenta && !momenta.empty())
    this->alps::scheduler::Task::parms.erase("TOTAL_MOMENTUM");
  this->finish();
}



template <class T, class M>
void DiagMatrix<T,M>::build_subspaces(const std::string& quantumnumbers)
{
  // split the string into tokens for the quantum numbers
  typedef boost::tokenizer<boost::char_separator<char> > tokenizer;
  boost::char_separator<char> sep(" ,");
  tokenizer tokens(quantumnumbers, sep);
  std::vector<std::string> quantumnumber_names;
  std::copy(tokens.begin(),tokens.end(),std::back_inserter(quantumnumber_names));
  // check for unevaluated constraints on these quantum numbers
  std::vector<string_pair> constraints;
  for (typename basis_descriptor_type::unevaluated_constraints_type::const_iterator  
         it =  this->basis().unevaluated_constraints().begin();
         it != this->basis().unevaluated_constraints().end(); ++it) {
    if (std::find(quantumnumber_names.begin(),quantumnumber_names.end(),it->first)!=quantumnumber_names.end())
      constraints.push_back(std::make_pair(it->first,boost::lexical_cast<std::string>(it->second)));
  }
  // get the range for each unevaluated quantum number      
  alps::basis_states_descriptor<short> basis_(this->basis(),this->graph());
  for (unsigned int i=0;i<constraints.size();++i) {
    half_integer_tuple qn= boost::make_tuple(total_type(0),total_type(0),total_type(1));
    for (unsigned int s=0;s<basis_.size();++s) {
      unsigned int k=alps::get_quantumnumber_index(constraints[i].first,basis_[s].basis());
      boost::get<0>(qn) += basis_[s].basis()[k].global_min();
      boost::get<1>(qn) += basis_[s].basis()[k].global_max();
      if (basis_[s].basis()[k].global_increment().is_odd())
        boost::get<2>(qn) = 0.5;
    }
    ranges_.push_back(std::make_pair(constraints[i],qn));
    std::cerr << "Quantumnumber " << constraints[i].first << " going from " 
              << boost::get<0>(qn) << " to " << boost::get<1>(qn) << " with increment "
              << boost::get<2>(qn) << "\n";
  }
}


template <class T, class M>
void DiagMatrix<T,M>::print() const
{
  std::cout << "------------------------------------------------------------------------------------------\n";
  std::cout << "Eigenvectors for the sector with parameters";
  std::cout << this->get_parameters();
  std::cout << "\n\nBasis:\n";
  this->print_basis(std::cout);
  std::cout << "\n\nVectors:\n";
  this->print_eigenvectors(std::cout);
}


template <class T, class M>
void DiagMatrix<T,M>::save_eigenvectors()
{
  std::vector<int> basis;
  typedef typename alps::hamiltonian_matrix<M>::basis_states_type::const_iterator state_iterator;
  for (state_iterator it = this->states_vector().begin(); it != this->states_vector().end(); ++it)
    std::copy(it->begin(), it->end(), std::back_inserter(basis));
  this->basis_states_.push_back(basis);
  this->eigenvectors_.push_back(std::vector<value_type>());
  append_eigenvectors(this->eigenvectors_.back());
  if (this->sector_files())
    this->write_sector_file(this->eigenvectors_.size() - 1);
}


template <class T, class M>
void DiagMatrix<T,M>::perform_measurements()
{
  typedef std::pair<std::string,std::string> string_pair;
  
  if (this->print_vectors())
    print();
  if (this->save_vectors())
    save_eigenvectors();
  
  alps::EigenvectorMeasurements<value_type> meas(*this);
  if (this->calc_averages()) {

    // perform measurements

    for (string_pair const& ex : this->average_expressions) {
      //std::cerr << "Evaluating " << ex.first << "\n";
      alps::SiteOperator op(ex.second+"(i)/"+ boost::lexical_cast<std::string>(this->num_sites()),"i");
      this->substitute_operators(op,this->alps::scheduler::Task::parms);
      meas.average_values[ex.first] = calculate(op);
    }

    // calculate local measurements
    if (!this->uses_translation_invariance()) {
      for (string_pair const& ex : this->local_expressions) {
        //std::cerr << "Evaluating " << ex.first << "\n";
        if (this->has_bond_operator(ex.second)) {
          for (bond_iterator bit=this->bonds().first; bit!=this->bonds().second;++bit) {
            std::vector<value_type> av = calculate(ex.second,*bit);
            meas.local_values[ex.first].resize(av.size());
            for (unsigned i=0;i<av.size();++i)
              meas.local_values[ex.first][i].push_back(av[i]);
          }
        }
        else {
          for (site_iterator sit=this->sites().first; sit!=this->sites().second;++sit) {
            std::vector<value_type> av = calculate(ex.second,*sit);
            meas.local_values[ex.first].resize(av.size());
            for (unsigned i=0;i<av.size();++i)
              meas.local_values[ex.first][i].push_back(av[i]);
          }
        }
      }
    }
    
    // calculate correlations
    typedef std::pair<std::string,std::pair<std::string,std::string> > string_string_pair_pair;
    for (string_string_pair_pair const& ex : this->correlation_expressions) {
      //std::cerr << "Evaluating " << ex.first << "\n";
      std::vector<bool> done(this->num_distances(),false);
      for (site_iterator sit1=this->sites().first; sit1!=this->sites().second ; ++sit1) {
        for (site_iterator sit2=this->sites().first; sit2!=this->sites().second ; ++sit2) {
          std::size_t d = alps::scheduler::DiagTask<T>::distance(*sit1,*sit2);
          if (!done[d] || this->uses_translation_invariance()) {
            std::vector<value_type> av;
            if (*sit1 == *sit2) {
              alps::SiteOperator op(ex.second.first+"(i)*"+ex.second.second+"(i)","i");
              this->substitute_operators(op,this->alps::scheduler::Task::parms);
              av = calculate(op,*sit1);
            }
            else {
              alps::BondOperator op(ex.second.first+"(i)*"+ex.second.second+"(j)","i","j");
              this->substitute_operators(op,this->alps::scheduler::Task::parms);
              av = calculate(op,std::make_pair(*sit1,*sit2));
            }
            meas.correlation_values[ex.first].resize(av.size());
            for (unsigned i=0;i<av.size();++i) {
              if (meas.correlation_values[ex.first][i].size()<=d)
                meas.correlation_values[ex.first][i].resize(d+1);
              meas.correlation_values[ex.first][i][d] += (av[i] / 
                   static_cast<double>(this->uses_translation_invariance() ? this->multiplicities_[d] : 1.));
            }
            done[d]=true;
          }
        }
      }
    }



    // calculate structure factor
    for (string_string_pair_pair const& ex : this->structurefactor_expressions) {
      //std::cerr << "Evaluating " << ex.first << "\n";
      boost::multi_array<std::vector<value_type>,2> corrs(boost::extents[this->num_sites()][this->num_sites()]);
      for (site_iterator sit1=this->sites().first; sit1!=this->sites().second ; ++sit1)
        for (site_iterator sit2=this->sites().first; sit2!=this->sites().second ; ++sit2)
          if (*sit1 == *sit2) {
            alps::SiteOperator op(ex.second.first+"(i)*"+ex.second.second+"(i)","i");
            this->substitute_operators(op,this->alps::scheduler::Task::parms);
            corrs[*sit1][*sit2] = calculate(op,*sit1);
          }
          else {
            alps::BondOperator op(ex.second.first+"(i)*"+ex.second.second+"(j)","i","j");
            this->substitute_operators(op,this->alps::scheduler::Task::parms);
              corrs[*sit1][*sit2] = calculate(op,std::make_pair(*sit1,*sit2));
          }
      
      // do Fourier-transformed emasurements
      for (typename alps::graph_helper<>::momentum_iterator mit=this->momenta().first; mit != this->momenta().second; ++mit) {
        std::vector<value_type> av;
        av.clear();
        for (site_iterator sit1=this->sites().first; sit1!=this->sites().second ; ++sit1)
          for (site_iterator sit2=this->sites().first; sit2!=this->sites().second ; ++sit2) {
          if (av.size() < corrs[*sit1][*sit2].size())
            av.resize(corrs[*sit1][*sit2].size());
          for (unsigned i=0;i<corrs[*sit1][*sit2].size();++i)
          {
            double phase1 = alps::numeric::scalar_product(this->momentum(*mit), alps::scheduler::DiagTask<T>::coordinate(*sit1));
            double phase2 = alps::numeric::scalar_product(this->momentum(*mit), alps::scheduler::DiagTask<T>::coordinate(*sit2));
            av[i] += std::real(corrs[*sit1][*sit2][i]
                      * std::conj( std::complex<double>(std::cos(phase1), std::sin(phase1)) )
                      * std::complex<double>(std::cos(phase2), std::sin(phase2))
                     ) / static_cast<double>(this->num_sites());
          }
        }
        if (meas.structurefactor_values[ex.first].size() < av.size())
          meas.structurefactor_values[ex.first].resize(av.size());
        for (unsigned i=0;i<av.size();++i)
          meas.structurefactor_values[ex.first][i].push_back(av[i]); 
      }
    }


  }
  this->measurements_.push_back(meas);
}


template <class T, class M>
template <class Op>
std::vector<T> DiagMatrix<T,M>::calculate(Op const& op) const
{
  
  return calculate(this->template operator_matrix<operator_matrix_type>(op));
}

template <class T, class M>
template <class Op, class D>
std::vector<T> DiagMatrix<T,M>::calculate(Op const& op, D const& s) const
{
  return calculate(this->template operator_matrix<operator_matrix_type>(op,s));
}

template <class T, class M>
template <class Op, class D>
std::vector<T> DiagMatrix<T,M>::calculate(Op const& op, std::pair<D,D> const& s) const
{
  return calculate(this->template operator_matrix<operator_matrix_type>(op,s.first,s.second));
}


