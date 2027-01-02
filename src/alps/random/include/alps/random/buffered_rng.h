/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1994-2009 by Matthias Troyer <troyer@itp.phys.ethz.ch>,
*                            Synge Todo <wistaria@comp-phys.org>,
*                            Mario Ruetti <mruetti@gmx.net>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

/// \file buffered_rng.h
/// \brief contains an efficient buffered implementation of a runtime-polymorphic random number generator

#ifndef ALPS_RANDOM_H
#define ALPS_RANDOM_H

#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <alps/config.h>
#include <alps/random/pseudo_des.h>
#include <alps/random/seed.h>
#include <random>
#include <boost/random/mersenne_twister.hpp>

#include <limits>
#include <type_traits>
#include <boost/generator_iterator.hpp>
#include <boost/detail/workaround.hpp>

#include <iostream>
#include <vector>

namespace alps {

/// \brief abstract base class of a runtime-polymorphic random number generator
///
/// In order to mask the abstraction penalty, the derived generators
/// do not produce single random numbers at each call, but instead a
/// large buffer is filled in a virtual function call, and then
/// numbers from this buffer used when operator() is called.
class buffered_rng_base
{
public:
  /// we create random numbers of type uint32_t
  typedef uint32_t result_type;
  typedef std::vector<result_type> buffer_type;

  static const bool has_fixed_range = false;

  /// \brief the constructor
  /// \param b the size of the buffer
  buffered_rng_base(std::size_t b=10240)
   : buf_(b), ptr_(buf_.end()) {}

  buffered_rng_base(const buffered_rng_base& gen)
  {
    buf_ = gen.buf_;
    ptr_ = buf_.begin()+(gen.ptr_-const_cast<buffer_type&>(gen.buf_).begin());
  }

  virtual ~buffered_rng_base() {}

  /// \brief returns the next random number
  ///
  /// numbers are taken from the buffer, which is refilled by a call
  /// to fill_buffer when it gets empty
  result_type operator()() {
    if(ptr_==buf_.end()) {
      fill_buffer();
      ptr_=buf_.begin();
    }
    return *ptr_++;
  }

  // The engine has already advanced past these words.
  buffer_type unread_words() const {
    return buffer_type(buffer_type::const_iterator(ptr_), buf_.end());
  }

  void restore_unread_words(const buffer_type& words) {
    if (words.size() > buf_.size())
      throw std::runtime_error("RNG checkpoint exceeds buffer capacity");
    ptr_ = buf_.end() - words.size();
    std::copy(words.begin(), words.end(), ptr_);
  }

  template <class OutputIterator>
  OutputIterator generate_n(std::size_t n, OutputIterator it);

  /// seed with an unsigned integer
  virtual void seed(uint32_t) = 0;
  /// seed with the default value
  virtual void seed() =0;
  /// seed with the pseudo_des generator
  virtual void seed(pseudo_des& inigen) = 0;
  /// seed from a seed sequence; the default seeds with one 32-bit word drawn
  /// from it, so generators derived outside ALPS keep working
  virtual void seed(std::seed_seq& seq) {
    uint32_t word;
    seq.generate(&word, &word + 1);
    seed(word);
  }
  /// write the state to a std::ostream
  virtual void write(std::ostream&) const =0;
  /// read the state from a std::istream
  virtual void read(std::istream&)=0;

  /// write the full state (including buffer) to a std::ostream
  virtual void write_all(std::ostream& os) const = 0;
  /// read the full state (including buffer) from a std::istream
  virtual void read_all(std::istream&) = 0;

  virtual result_type min() const = 0;
  virtual result_type max() const = 0;

protected:
  std::vector<result_type> buf_;
  std::vector<result_type>::iterator ptr_;

private:
  /// refills the buffer
  virtual void fill_buffer() = 0;
};

/// a concrete implementation of a buffered random number generator
/// \param RNG the type of random number generator
template <class RNG> class buffered_rng : public buffered_rng_base
{
private:
  static_assert(::std::is_same<typename RNG::result_type, uint32_t>::value);

public:
  /// constructs a default-seeded generator
  buffered_rng() : rng_() {}
  /// constructs a generator by copying the argument
  /// \param rng generator to be copied
  buffered_rng(RNG rng) : rng_(rng) {}

  template <class IT>
  void seed(IT start, IT end) { rng_.seed(start, end); }
  /// seed from an integer using seed_with_sequence
  /// \sa seed_with_sequence()
  void seed(uint32_t s) { seed_with_sequence(rng_,s); }
  void seed();
  /// seed with the pseudo_des generator
  void seed(pseudo_des& inigen) { seed_with_generator(rng_, inigen); }
  /// seed from a seed sequence
  void seed(std::seed_seq& seq) { rng_.seed(seq); }

  result_type min() const { return rng_.min(); }
  result_type max() const { return rng_.max(); }

  virtual void write(std::ostream&) const;
  virtual void read(std::istream&);
  virtual void write_all(std::ostream&) const;
  virtual void read_all(std::istream&);

protected:
  void fill_buffer();
  RNG rng_;
};

template <class RNG>
void buffered_rng<RNG>::seed()
{
  rng_.seed();
}

template <class RNG>
void buffered_rng<RNG>::read(std::istream& is)
{
  ptr_ = buf_.end(); // Discard any words prefetched before loading.
  is >> rng_;
}

template <class RNG>
void buffered_rng<RNG>::write(std::ostream& os) const
{
  os << rng_;
}

template <class RNG>
void buffered_rng<RNG>::read_all(std::istream& is)
{
  int32_t n;
  is >> n;
  ptr_ = buf_.end() - n;
  for (std::vector<result_type>::iterator itr = ptr_; itr != buf_.end(); ++itr)
    is >> *itr;
  is >> rng_;
}

template <class RNG>
void buffered_rng<RNG>::write_all(std::ostream& os) const
{
  int32_t n = buf_.end() - ptr_;
  os << n << ' ';
  for (std::vector<result_type>::iterator itr = ptr_; itr != buf_.end(); ++itr)
    os << *itr << ' ';
  os << rng_;
}

template <class RNG>
void buffered_rng<RNG>::fill_buffer()
{
  // std::generate(buf_.begin(),buf_.end(),gen_);
  std::vector<result_type>::iterator xx = buf_.begin();
  while (xx != buf_.end())
  {
    *xx = rng_();
    ++xx;
  }
}

} // end namespace

namespace alps {

/// writes the state of the generator to a std::ostream
/// \sa buffered_rng_base
inline std::ostream& operator<<(std::ostream& os, const buffered_rng_base& r) {
  r.write(os);
  return os;
}

/// reads the state of the generator from a std::istream
/// \sa buffered_rng_base
inline std::istream& operator>>(std::istream& is, buffered_rng_base& r) {
  r.read(is);
  return is;
}

} // end namespace alps

#endif // ALPS_RANDOM_H
