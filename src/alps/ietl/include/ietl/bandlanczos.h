/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 2001-2010 by Rene Villiger <rvilliger@smile.ch>,
*                            Prakash Dayal <prakash@comp-phys.org>,
*                            Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id: bandlanczos.h,v 1.14 2003/09/05 08:12:38 troyer Exp $ */

// Band (block) Lanczos of Freund for the lowest or highest eigenvalues of a
// Hermitian matrix, with p starting vectors. Ritz values within ghost_tol count
// as one eigenvalue; their number is its multiplicity, which is reliable only up
// to p and before copies from lost orthogonality appear (ghost_discarding
// removes those of single eigenvalues). No reorthogonalization:
// calculate_eigenvectors repeats the recurrence. Throws when it does not
// converge within max_iter iterations.
#ifndef IETL_BANDLANCZOS_H
#define IETL_BANDLANCZOS_H

#include <vector>
#include <algorithm>
#include <functional>
#include <stdexcept>
#include <ietl/complex.h>
#include <ietl/fmatrix.h>
#include <ietl/traits.h>
#include <ietl/iteration.h>
#include <ietl/vectorspace.h>
#include <Eigen/Core>
#include <Eigen/Eigenvalues>

namespace ietl {  
  
  class indexer { // class indexer starts
  public:
    indexer(int pc);
    ~indexer();
    int cnv(int j);
    void next();
    void deflate(int old);
  private:
    std::vector<int> location_;
    std::vector<bool> deflated_;
    int pc_;
    int lastloc_;
    int lastvec_;
  };
  
  template <class MATRIX, class VS>  // class bandlanczos starts
    class bandlanczos {
    public:
    typedef typename VS::vector_type vector_type;
    typedef typename VS::scalar_type scalar_type;
    typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
    typedef std::vector<scalar_type> eigenvec_type;
    
    bandlanczos(const MATRIX& matrix,const VS& vec, const int& p);
    ~bandlanczos();
    
    template <class GEN, class ITER> void calculate_eigenvalues(ITER& iter,
                                                                const GEN& gen);
    template <class GEN, class ITER> void calculate_eigenvectors(ITER& iter,
                                                                 const GEN& gen);
     
    const std::vector<vector_type>& eigenvectors();
    const std::vector<int>& multiplicities();
    const std::vector<magnitude_type>& eigenvalues();
    
    private:
    bool convergence_test(const int dim, int pc, const std::vector<magnitude_type>& candidate_norms, int evs, magnitude_type dep_tol, magnitude_type ghost_tol, bool ghost_discarding, bool low);
    int calc_approx_eigenvalues(const int& dim, int evs, magnitude_type ghost_tol, bool ghost_discarding, bool low); // store evs eigenvalues, if evs==-1, store all of them
    void getev_(const int dim, magnitude_type w[]);
    
    const MATRIX& matrix_;
    VS vecspace_;
    int p_;
    int n_;
    FortranMatrix<scalar_type> tmat, Tjpr;
    mutable std::vector<magnitude_type> eigenvals;
    mutable std::vector<vector_type> reigenvecs;
    mutable std::vector<eigenvec_type> eigenvecs;
    mutable std::vector<int> multiplicity;
    std::vector<vector_type> v;
    std::vector<vector_type> start_;  // the p starting vectors, reused for the eigenvectors
    int dim_;  // the dimension of the band matrix of the last calculate_eigenvalues
   };      
  
  // C L A S S :   I N D E X E R /////////////////////////////////////////////  
  inline indexer::indexer(int pc) : location_(2*pc+1), deflated_(2*pc+1) {
    pc_=pc;
    lastloc_=pc;
    lastvec_=pc;
    for (int i=0;i<(2*pc+1);i++) {  
      location_[i] = i;
      deflated_[i] = false; 
    }        
  }   
  inline indexer::~indexer() {}
  
  inline int indexer::cnv(int j) {      
    return std::find(location_.begin(),location_.end(),j) - location_.begin();
  }
  
  inline void indexer::next(){
    lastvec_++;
    do {
      lastloc_++;
      if (lastloc_ == location_.size() )
        lastloc_=0;
    } while (deflated_[lastloc_]);
    location_[lastloc_] = lastvec_;
  }
  
  inline void indexer::deflate(int old) {
    pc_--;
    int place = std::find(location_.begin(),location_.end(),old) - location_.begin();
    deflated_[place] = true;
  }  
  // E N D   O F   C L A S S   I N D E X E R /////////////////////////////////   
     
   // C L A S S :   B A N D L A N C Z O S /////////////////////////////////////   
  template <class MATRIX, class VS>
    bandlanczos<MATRIX, VS>::bandlanczos(const MATRIX& matrix,const VS& vec,
                                         const int& p) : matrix_(matrix), p_(p), 
    vecspace_(vec),v(2*p+1),tmat(1,1),Tjpr(1,1),dim_(0) {
    n_ = vec_dimension(vecspace_);
  }      
  template <class MATRIX, class VS>
    bandlanczos<MATRIX, VS>::~bandlanczos() { }
  
  template <class MATRIX, class VS>
    const std::vector<int>& bandlanczos<MATRIX, VS>::multiplicities() {
    return multiplicity;
  }
  
  template <class MATRIX, class VS>
    const std::vector<typename bandlanczos<MATRIX, VS>::magnitude_type>& bandlanczos<MATRIX, VS>::eigenvalues() {
    return eigenvals;
  }
   
  template <class MATRIX, class VS>
    const std::vector<typename bandlanczos<MATRIX, VS>::vector_type>& bandlanczos<MATRIX, VS>::eigenvectors() {
    return reigenvecs;
  }
  
  template <class MATRIX, class VS> template <class GEN, class ITER> 
    void bandlanczos<MATRIX, VS>::calculate_eigenvectors(ITER& iter, const GEN& gen) {
    magnitude_type rnorm;
    scalar_type cnorm;
    int j,k,k0,i;
    reigenvecs = std::vector<vector_type>(eigenvecs.size());
    for (i=0;i<reigenvecs.size();i++)
      reigenvecs[i] = new_vector(vecspace_);
    
    // set v_k starting vectors for k=1,...,p
    indexer index(p_);
    int pc=p_;
    v = std::vector<vector_type>(2*p_+1);
    for (i=0;i<(2*p_+1);i++)
      v[i] = new_vector(vecspace_);
    // the starting vectors of calculate_eigenvalues, which the eigenvectors in
    // the Krylov basis refer to
    if (start_.size() != std::size_t(p_))
      throw std::logic_error("bandlanczos: call calculate_eigenvalues before calculate_eigenvectors");
    for (int x=0;x<p_;x++)
      v[x] = start_[x];
    
    // set I={}
    std::vector<int> I;
    for (j=0;(j<dim_ && pc>0);j++) {
      
      // compute |v_j|_2
      rnorm=ietl::two_norm(v[index.cnv(j)]);
      
      //  decide if v_j should be deflated
      if (rnorm < iter.def_tol()) {        
        // if (j-p_c) > 0 set I = I and {j-p_c}
        if ( (j-pc)>=0 ) {
          I.push_back(j-pc);
          index.deflate(j-pc);
        }
        
        // set p_c = p_c -1
         pc--;
         
         // if p_c = 0 set j=j-1 and stop
         if (pc==0)
           continue;
         else {             
           // for k=j,...,j+p_c-1  set  v_k = v_{k+1}
           for (k=j;k<j+pc;k++)
             std::swap(v[index.cnv(k)],v[index.cnv(k+1)]);
           
           // return to compute |v_j|_2
           j--;
           continue;
         }  // END OF (if (pc==0)
      } // END OF if (norm<dtol)
      
      // normalize v_j = v_j / t_{j,j-p_c}
      v[index.cnv(j)]/=rnorm;
      
      // for k=j+1,...,j+p_c-1  set v_k = v_k - v_j t_{j,k-p_c}
      for (k=j+1;k<j+pc;k++) {
        cnorm = ietl::dot(v[index.cnv(j)],v[index.cnv(k)]);
        v[index.cnv(k)] -=cnorm*v[index.cnv(j)];
      } // END OF for (k=j+1;k<j+pc;k++)
      
      // v_j now won't be modified anymore. It's a Krylov basis vector, thus can be used
      // to transform the eigenvectors in the Krylov basis back to the original basis
      for (i=0;i<eigenvecs.size();i++)
        reigenvecs[i] += eigenvecs[i][j]*v[index.cnv(j)];
      
      // compute v_{j+p_c} = A v_j
      ietl::mult(matrix_, v[index.cnv(j)], v[index.cnv(j+pc)]);
       
      // set k0 = max{1,j-p_c}. For k=k0,...,j-1 
      k0 = ( (j-pc)>0 ? j-pc : 0 );
      for (k=k0;k<j;k++) // set v_{j+p_c} = v_{j+pc} - v_k t_{k,j}
        v[index.cnv(j+pc)] -=tmat(k,j)*v[index.cnv(k)];
      
      // for k in I and {j} (in ascending order)
      std::sort(I.begin(),I.end());
      for (i=0;i<I.size()+1;i++) {           
        // set v_{j+p_c} = v_{j+p_c} - v_k t_{k,j}
        if (i==I.size()) 
          k=j; 
        else 
          k=I[i];
        cnorm=ietl::dot(v[index.cnv(k)],v[index.cnv(j+pc)]);
        v[index.cnv(j+pc)]-=cnorm*v[index.cnv(k)];
      } 
      
      index.next();
    } // END OF for (j=0;....)
    
    // normalize the eigenvectors which are now given in the original basis
    for (i=0;i<reigenvecs.size();i++)
      reigenvecs[i]/=ietl::two_norm(reigenvecs[i]);
  }
  
  template <class MATRIX, class VS> template <class GEN, class ITER>
    void bandlanczos<MATRIX, VS>::calculate_eigenvalues(ITER& iter, const GEN& gen) {
    magnitude_type rnorm;
    scalar_type cnorm;
    int j,k,k0,i;
    tmat.resize(iter.max_iter()+1, iter.max_iter()+1);
    std::fill(tmat.data(), tmat.data() + (iter.max_iter()+1)*(iter.max_iter()+1), scalar_type(0));
    
    // set v_k starting vectors for k=1,...,p
    indexer index(p_);
    for (i=0;i<(2*p_+1);i++)
      v[i] = new_vector(vecspace_);
    // generate from one copy of gen, so that the p starting vectors differ
    // also for a generator that is copied by value
    GEN g(gen);
    for (int x=0;x<p_;x++)
      ietl::generate(v[x],std::ref(g));
    start_.assign(v.begin(), v.begin()+p_);
         
    // set p_c = p  and I = {}
    int pc=p_;
    std::vector<int> I;
    
    // start iteration until max_iterations reached or pc=0
    dim_ = 0;
    bool converged = false;
    for (j=0;( (j<=iter.max_iter()) && (pc>0) );j++) {
      ++iter;
      
      // compute |v_j|_2
      rnorm=ietl::two_norm(v[index.cnv(j)]);
      
      // decide if v_j should be deflated
      if (rnorm < iter.def_tol()) {
        // if j-p_c > 0 set I=I and {j-p_c}
        if ((j-pc)>=0) {
          I.push_back(j-pc);
          index.deflate(j-pc);
        }
        
        // set p_c = p_c -1
        pc--;
        
        // if p_c = 0 set j=j-1 and stop
        if (pc==0)
          continue;
        else {                   
          // for k=j, j+1, ... , j+p_c-1  set  v_k = v_{k+1}
          for (k=j;k<j+pc;k++)
            std::swap(v[index.cnv(k)],v[index.cnv(k+1)]);
          
          // return to compute |v_j|_2
          j--;
          --iter;
          continue;
        }  // END OF (if (pc==0)
      } // END OF if (norm<dtol)
      
      // set t_{j, j-p_c} = |v_j|_2 and normalize v_j = v_j / t_{j, j-p_c}
      if (j-pc>=0)
        tmat(j,j-pc) = rnorm;
      v[index.cnv(j)] /= rnorm;
           
      // for k=j+1, ... , j+p_c -1
      for (k=j+1;k<j+pc;k++) {               
        // set t_{j, k-p_c} = v_j^\star v_k  and  v_k = v_k - v_j t_{j, k-p_c}
        cnorm = ietl::dot(v[index.cnv(j)],v[index.cnv(k)]);
        if (k-pc>=0)
          tmat(j,k-pc) = cnorm;
        v[index.cnv(k)] -= cnorm * v[index.cnv(j)];
      }
      
      // compute v_{j+p_c} = A v_j
      ietl::mult(matrix_, v[index.cnv(j)], v[index.cnv(j+pc)]);
      
      // set k_0 = max{1,j-p_c}. For k=k0,...,j-1
      k0 = ( (j-pc) > 0 ? j-pc : 0 );
      for (k=k0;k<j;k++) {               
              // set t_{k,j} = \bar{t_{j,k}} and v_{j+p_c} = v_{j+p_c} - v_k t_{k,j}
        tmat(k,j) = ietl::conj(tmat(j,k));
        v[index.cnv(j+pc)] -= tmat(k,j) * v[index.cnv(k)];
      }
      
      // for k in I and {j} (in ascending order)
      std::sort(I.begin(),I.end());
      for (i=0;i<I.size()+1;i++) {             
        // set t_{k,j} = v_k^\star v_{j+p_c}  and  v_{j+p_c} = v_{j+p_c} - v_k t_{k,j}
        if (i==I.size()) k=j; else k=I[i];
        cnorm=ietl::dot(v[index.cnv(k)],v[index.cnv(j+pc)]);
        tmat(k,j) = cnorm;
        v[index.cnv(j+pc)] -= cnorm * v[index.cnv(k)];
      }
           
      // for k in I
      for (i=0;i<I.size();i++) {               
        // set t_{j,k} = \bar{t_{k,j}}
        k=I[i];
        tmat(j,k) = ietl::conj(tmat(k,j));
      }
      
      // test for convergence. Column j-pc+1+q of A V_j adds the candidate
      // vector v_{j+1+q} to V_j T_j, for q = 0, ..., pc-1.
      dim_ = j+1;
      std::vector<magnitude_type> candidate_norms(pc);
      for (int q=0;q<pc;q++)
        candidate_norms[q] = ietl::two_norm(v[index.cnv(j+1+q)]);
      if ( convergence_test(j+1, pc, candidate_norms, iter.evs(), iter.dep_tol(), iter.ghost_tol(), iter.ghost_discarding(), iter.low()) == true ) {
        converged = true;
        break;
      }
      index.next();
    } // END OF for (j=0;....)
    // pc = 0: the Krylov space is exhausted, and its eigenvalues are exact
    if (!converged && pc > 0)
      throw std::runtime_error("bandlanczos: no convergence within the maximum number of iterations");
    calc_approx_eigenvalues(dim_, iter.evs(), iter.ghost_tol(), iter.ghost_discarding(), iter.low());
    if (eigenvals.size() < std::size_t(iter.evs()))
      throw std::runtime_error("bandlanczos: the start vectors contain fewer distinct levels than wanted");
    // can be used for debugging, this returns ALL computed eigenvalues, even when not converged...
    // calc_approx_eigenvalues(iter.iterations()+1, -1, iter.ghost_tol(), iter.ghost_discarding(), iter.low());
  }
  
  // Converged when every wanted Ritz pair (theta, V_j s) has a residual
  // |A V_j s - theta V_j s| <= sum_q |s_{dim-pc+q}| |v_{dim+q}| below dep_tol.
  template <class MATRIX, class VS>
    bool bandlanczos<MATRIX, VS>::convergence_test(const int dim, int pc, const std::vector<magnitude_type>& candidate_norms, int evs, magnitude_type dep_tol, magnitude_type ghost_tol, bool ghost_discarding, bool low) {
    if (dim<evs)  // cannot have converged, because dim of tridiagonal matrix is smaller than #wanted ev 
      return false;
    int num_evs = calc_approx_eigenvalues(dim,-1, ghost_tol,ghost_discarding,low);
    if (num_evs < evs)        // cannot have converged, we have less eigenvalues than wanted
      return false;
    magnitude_type norm=0;
    for (int i=0;i<evs;i++) {
      magnitude_type resid = 0;
      for (int q=0;q<pc;q++)
        if (dim-pc+q >= 0)
          resid += std::abs(eigenvecs[i][dim-pc+q]) * candidate_norms[q];
      norm = ( resid > norm ? resid : norm );
    }
    return norm <= dep_tol;
  }
   
  template<class MATRIX, class VS>
    int bandlanczos<MATRIX, VS>::calc_approx_eigenvalues(const int& dim, int evs, magnitude_type ghost_tol, bool ghost_discarding, bool low) {
    eigenvals = std::vector< magnitude_type >();
    eigenvecs = std::vector< eigenvec_type >();
    multiplicity = std::vector< int >();
    eigenvec_type vec(dim);
    Tjpr.resize(dim,dim);
    for (int i=0;i<dim;i++) for (int j=0;j<=i;j++)
      Tjpr(j,i) = tmat(j,i);
    magnitude_type* w = new magnitude_type[dim];
    getev_(dim, w);
    int* mult = new int[dim];
    int* evpl = new int[dim];// Stores the index of w, where the eigenvals are (second ev is at place 7 -> evpl[7]=2)
    // bool ghost[dim];
    bool* ghost = new bool[dim];
    int num_evs;
    int discarded=0; // number of ghosts, is substracted from #eigenvalues of T to get #ev of the original matrix
    evpl[0] = 0;
    mult[0] = 1;
    ghost[0]= false;
    num_evs=1;
    for (int i=0;i<dim-1;i++) {
      if ( std::abs((w[i] - w[i+1]) ) > ghost_tol) {
        evpl[num_evs] = i+1;
        mult[num_evs] = 1;
        ghost[num_evs]= false;
        num_evs++;
      } 
      else
        mult[num_evs-1]++;
    }
    for (int i=0;i<num_evs;i++) {
      for (int j=0;j<dim;j++)
        if (low)
          vec[j] = Tjpr(j,evpl[i]);
        else
          vec[j] = Tjpr(j,evpl[num_evs-i-1]);  // CHANGE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      eigenvecs.push_back(vec);
    }
    if (((num_evs>evs) && (ghost_discarding)) && (dim>1)) {
      Tjpr.resize(dim-1,dim-1);
      for (int i=1;i<dim;i++)
        for (int j=1;j<=i;j++)
          Tjpr(j-1,i-1) = tmat(j,i);
      magnitude_type* w2 = new magnitude_type[dim-1];
      getev_(dim-1,w2);
      for (int i=0;i<num_evs;i++) {
        if (mult[i]==1) {
          for (int j=0;j<dim-1;j++) {
            if ( std::abs( (w2[j] - w[evpl[i]]) ) < ghost_tol) {
              ghost[i]=true;
              if (low)
                eigenvecs.erase(eigenvecs.begin()+i-discarded,eigenvecs.begin()+i+1-discarded);
              else
                eigenvecs.erase(eigenvecs.begin()+num_evs-i-1,eigenvecs.begin()+num_evs-i); // CHANGE !!!
              discarded++;
            }
          }
        }
      }
      delete[] w2;
    }
    if (evs == -1)
      for (int i=0;i<num_evs;i++) {
        if (low){
          if (!ghost[i]) {
            eigenvals.push_back(w[evpl[i]]);
            multiplicity.push_back(mult[i]);
          }
        }
        else {
          if (!ghost[num_evs-i-1]) {                  
            eigenvals.push_back(w[evpl[num_evs-i-1]]); // CHANGE
            multiplicity.push_back(mult[num_evs-i-1]); // CHANGE
          }
        }
      }
    else {
      discarded = 0; // now used to check if we already stored the wanted eigenvalues
      for (int i=0;( (i<num_evs) && (discarded<evs) ); i++) {
        if ( low ) {
          if (!ghost[i]) {
            eigenvals.push_back(w[evpl[i]]);
            multiplicity.push_back(mult[i]);
            discarded++;
          }
           }
        else {
          if (!ghost[num_evs-i-1]) {
            eigenvals.push_back(w[evpl[num_evs-i-1]]);  // CHANGE
            multiplicity.push_back(mult[num_evs-i-1]);  // CHANGE
            discarded++;
          }
        }
      }
      eigenvecs.erase(eigenvecs.begin()+discarded,eigenvecs.end());
    } 
    delete[] w;
    delete[] mult;
    delete[] evpl;
    delete[] ghost;
    if (evs == -1)
      return num_evs-discarded;
    else
      return discarded;       
  }
      
  // Eigenvalues (ascending) of the Hermitian matrix whose upper triangle is in
  // Tjpr; Tjpr is overwritten with the eigenvectors, as LAPACK's syev/heev did.
  template<class MATRIX, class VS>
    void bandlanczos<MATRIX, VS>::getev_(const int dim, magnitude_type w[]) {
    typedef Eigen::Matrix<scalar_type, Eigen::Dynamic, Eigen::Dynamic> dense_matrix;
    dense_matrix T(dim, dim);
    for (int i=0;i<dim;i++)
      for (int j=0;j<=i;j++) {
        T(j,i) = Tjpr(j,i);
        T(i,j) = ietl::conj(Tjpr(j,i));
      }
    Eigen::SelfAdjointEigenSolver<dense_matrix> solver(T);
    if (solver.info() != Eigen::Success)
      throw std::runtime_error("bandlanczos: the eigenproblem of the band matrix failed");
    for (int i=0;i<dim;i++) {
      w[i] = solver.eigenvalues()(i);
      for (int j=0;j<dim;j++)
        Tjpr(j,i) = solver.eigenvectors()(j,i);
    }
  }
  
  // E N D   O F   C L A S S   B A N D L A N C Z O S /////////////////////////
}
#endif
