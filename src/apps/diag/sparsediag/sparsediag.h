/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1994-2005 by Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include "../diag.h"
#include <alps/numeric/real.hpp>
#include <boost/numeric/ublas/matrix_sparse.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <ietl/interface/ublas.h>
#include <ietl/vectorspace.h>
#include <ietl/lanczos.h>
#include <boost/random.hpp>
#include <complex>

template <class T>
class SparseDiagMatrix : public DiagMatrix<T, boost::numeric::ublas::mapped_vector_of_mapped_vector<T, boost::numeric::ublas::row_major> >
{
public:
  typedef DiagMatrix<T, boost::numeric::ublas::mapped_vector_of_mapped_vector<T, boost::numeric::ublas::row_major> > super_type;
  typedef T value_type;
  typedef typename super_type::magnitude_type magnitude_type;
  typedef typename super_type::matrix_type matrix_type;
  typedef typename super_type::site_iterator site_iterator;
  typedef typename super_type::site_descriptor site_descriptor;
  typedef typename boost::numeric::ublas::vector<value_type> vector_type;
  typedef typename super_type::size_type size_type;
  typedef typename super_type::mag_vector_type mag_vector_type;
  typedef typename super_type::half_integer_type half_integer_type;
  typedef typename super_type::operator_matrix_type operator_matrix_type;
  
  // settings, if given, are the parameters already read by read_parameters
  SparseDiagMatrix (const alps::ProcessList& where , const std::filesystem::path& p,
                    const alps::params* settings = 0);
  /// Defines the parameters sparsediag reads, with their defaults
  static void define_parameters(alps::params& parameters);
  /// A task's parameters, with the parameters `define_parameters` defines parsed
  /** @throws std::invalid_argument naming each of them that does not parse */
  static alps::params read_parameters(const alps::Parameters& parms);
  void do_subspace();
  void write_xml_body(alps::oxstream&, const std::filesystem::path&, bool) const;
  void print_eigenvectors(std::ostream& os) const;
  void append_eigenvectors(std::vector<value_type>& v) const;
private:
  
  std::vector<value_type> calculate(operator_matrix_type const& m) const;
  std::vector<vector_type> eigenvectors;
};

template <class T>
SparseDiagMatrix<T>::SparseDiagMatrix(const alps::ProcessList& where , const std::filesystem::path& p,
                                      const alps::params* settings)
 : super_type(where,p,true,&SparseDiagMatrix::define_parameters,settings)
{ 
  this->construct();
}

template <class T>
void SparseDiagMatrix<T>::define_parameters(alps::params& parameters)
{
  super_type::define_parameters(parameters);
  // without it, at most 10 per basis state and 1000
  if (parameters.supplied("MAX_ITERATIONS"))
    parameters.define<int>("MAX_ITERATIONS", "maximum number of Lanczos iterations");
}

template <class T>
alps::params SparseDiagMatrix<T>::read_parameters(const alps::Parameters& parms)
{
  alps::params parameters = super_type::read_parameters(parms, &SparseDiagMatrix::define_parameters);
  // the Lanczos iteration limit is unsigned
  if (parameters.exists("MAX_ITERATIONS") && parameters["MAX_ITERATIONS"].template as<int>() <= 0)
    boost::throw_exception(std::invalid_argument("parameter 'MAX_ITERATIONS' must be positive"));
  return parameters;
}


template <class T>
void SparseDiagMatrix<T>::write_xml_body(alps::oxstream& out, const std::filesystem::path& p, bool writeallxml) const
{
  if (writeallxml) {   
      // Get minimum energy (over all sectors)
      magnitude_type min_val = std::numeric_limits<magnitude_type>::max();
      magnitude_type exc_val = std::numeric_limits<magnitude_type>::max();
      for (typename std::vector<mag_vector_type>::const_iterator vit=this->eigenvalues_.begin(); vit!=this->eigenvalues_.end(); ++vit)
        if(vit->size()>=1) {
          if ((*vit)[0] < min_val) {
            exc_val = min_val;
            min_val = (*vit)[0];
            if (vit->size()>=2 && (*vit)[1] < exc_val)
              exc_val = (*vit)[1];
          }
          else if ((*vit)[0] < exc_val)
            exc_val = (*vit)[0];
        }

      out << alps::start_tag("AVERAGES");
      if (min_val!=std::numeric_limits<magnitude_type>::max())
        out << alps::start_tag("SCALAR_AVERAGE") << alps::attribute("name","Ground State Energy") << alps::no_linebreak
            << alps::start_tag("MEAN") << min_val << alps::end_tag("MEAN")
            << alps::end_tag("SCALAR_AVERAGE");
      if (exc_val!=std::numeric_limits<magnitude_type>::max())
        out << alps::start_tag("SCALAR_AVERAGE") << alps::attribute("name","Energy Gap") << alps::no_linebreak
            << alps::start_tag("MEAN") << alps::no_linebreak << exc_val-min_val << alps::end_tag("MEAN")
            << alps::end_tag("SCALAR_AVERAGE");
      out << alps::end_tag("AVERAGES");
  }
  super_type::write_xml_body(out,p,writeallxml);
}
   

template <class T>
void SparseDiagMatrix<T>::do_subspace()
{
  typedef ietl::vectorspace<vector_type> vectorspace_type;
  using alps::numeric::real;
  boost::lagged_fibonacci607 generator;
  mag_vector_type ev;
  this->build();
  if (this->dimension()==0)
    return;

  vectorspace_type vec(this->dimension());
  ietl::lanczos<matrix_type,vectorspace_type> lanczos(this->matrix(),vec);
  int n;
  
  if (this->dimension()>1) {
    int max_iter = this->settings().exists("MAX_ITERATIONS") ? this->settings()["MAX_ITERATIONS"].template as<int>()
                                                              : std::min(int(10*this->dimension()),1000);
    int num_eigenvalues = this->settings().exists("NUMBER_EIGENVALUES") ? this->settings()["NUMBER_EIGENVALUES"].template as<int>() : 1;
    ietl::lanczos_iteration_nlowest<double> iter(max_iter,num_eigenvalues);
    std::cerr << "Starting Lanczos \n";
    lanczos.calculate_eigenvalues(iter,generator);
    std::cerr << "Finished Lanczos\n";
    n=std::min(num_eigenvalues,int(lanczos.eigenvalues().size()));
    ev.resize(n);
    for (int i=0;i<n;++i) 
      ev[i]=lanczos.eigenvalues()[i];
  }
  else
  {
    ev.resize(1);
    ev[0]=real(value_type(this->matrix()(0,0)));
  }
  if (this->calc_vectors()) {
    if  (this->dimension()>1) {
      // calculate eigen vectors
      ietl::Info<magnitude_type> info; // (m1, m2, ma, eigenvalue, residualm, status).
  
      // measurements and SAVE_EIGENVECTORS need the vectors: stop rather than go on without them
      try {
        eigenvectors.clear();
        lanczos.eigenvectors(lanczos.eigenvalues().begin(),lanczos.eigenvalues().begin()+n,
                             std::back_inserter(eigenvectors),info,generator); 
      }
      catch (std::runtime_error& e) {
        boost::throw_exception(std::runtime_error(std::string("the Lanczos eigenvector calculation failed: ")
          + e.what()));
      }  
      // a vector Lanczos could not compute comes back as zeros, with its status in info
      for (int i=0;i<info.size();++i)
        if (info.error_info(i) != ietl::Info<magnitude_type>::ok)
          boost::throw_exception(std::runtime_error("the Lanczos eigenvector calculation failed for eigenvalue "
            + boost::lexical_cast<std::string>(i) + " of this sector"));
    }
    else {
      vector_type v(1);
      v[0]=1.;
      eigenvectors.push_back(v);
    }
  }
  this->perform_measurements();
  eigenvectors.clear();
  std::copy(ev.begin(),ev.end(),std::back_inserter(this->measurements_.rbegin()->average_values["Energy"]));
  this->eigenvalues_.push_back(ev);
}

template <class T>
std::vector<T> SparseDiagMatrix<T>::calculate(operator_matrix_type const& m) const
{
  using namespace boost::numeric::ublas;
  std::vector<value_type> av;
  for(typename std::vector<vector_type>::const_iterator it = eigenvectors.begin();it!=eigenvectors.end();it++)
    av.push_back(inner_prod(boost::numeric::ublas::conj(*it),prod(m,*it)));
  return av;
}

template <class T>
void SparseDiagMatrix<T>::append_eigenvectors(std::vector<value_type>& v) const
{
  for(typename std::vector<vector_type>::const_iterator it = eigenvectors.begin();it!=eigenvectors.end();it++)
    std::copy(it->begin(), it->end(), std::back_inserter(v));
}

template <class T>
void SparseDiagMatrix<T>::print_eigenvectors(std::ostream& os) const
{
  unsigned int n=0;
  for(typename std::vector<vector_type>::const_iterator it = eigenvectors.begin();it!=eigenvectors.end();it++)
    os << "Eigenvector# " << n++ << ":\n" << *it << "\n";
}
