/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1994-2006 by Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#ifndef ALPS_SCHEDULER_DIAG_HPP
#define ALPS_SCHEDULER_DIAG_HPP

#include <filesystem>
#include <alps/type_traits/norm_type.hpp>
#include <alps/scheduler/measurement_operators.h>
#include <alps/model/model_helper.h>
#include <alps/lattice/graph_helper.h>
#include <alps/scheduler/task.h>
#include <alps/params.hpp>
#include <alps/ngs/make_parameters_from_deprecated.hpp>

#include <alps/numeric/matrix/vector.hpp>
#include <alps/hdf5/numeric_vector.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/hdf5/complex.hpp>
#include <alps/type_traits/is_complex.hpp>

#include <boost/lexical_cast.hpp>
#include <Eigen/SparseCore>
#include <cstddef>

#include <iostream>
#include <sstream>
#include <stdexcept>

namespace alps { namespace scheduler {

template <class T, class G = typename graph_helper<>::graph_type>
class DiagTask : public scheduler::Task, public graph_helper<G>,  public model_helper<>,  public MeasurementOperators
{
public:
  typedef T value_type;
  typedef typename norm_type<value_type>::type magnitude_type;
  typedef alps::numeric::vector<value_type> vector_type;
  typedef alps::numeric::vector<magnitude_type> mag_vector_type;
  typedef model_helper<>::half_integer_type half_integer_type;
  // sparse matrix of an operator in the basis of a sector, stored by rows;
  // the wide index type keeps matrices with more than 2^31 elements valid
  typedef Eigen::SparseMatrix<T, Eigen::RowMajor, std::ptrdiff_t> operator_matrix_type;
  
  // define_parameters defines the parameters the task reads: a derived
  // class passes its own, which calls this class's. settings, if given, are
  // those parameters already read by read_parameters, as the factories do for
  // a new run; without them the task reads an existing output, as
  // fulldiag_evaluate and convert2xml do
  DiagTask (const ProcessList& where , const std::filesystem::path& p,bool delay_construct=false,
            void (*define_parameters)(alps::params&) = &DiagTask::define_parameters,
            const alps::params* settings = 0);

  /// Defines the parameters DiagTask reads, with their defaults
  static void define_parameters(alps::params& parameters);

  /// A task's parameters, with the parameters `define_parameters` defines parsed
  /** @param stored whether parms are those of an existing output: a NUMBER_EIGENVALUES
             that is not a positive integer is then ignored with a warning, so that
             outputs written before it was checked can still be read
      @throws std::invalid_argument naming each of them that does not parse */
  static alps::params read_parameters(const Parameters& parms, void (*define_parameters)(alps::params&),
                                      bool stored = false);

  void dostep() { throw std::logic_error("Cannot call dostep on the base class DiagTask"); }

  void save(hdf5::archive &) const;
  void load(hdf5::archive &);

  // version of the /spectrum layout written by save()
  static constexpr int spectrum_version_major = 1;
  static constexpr int spectrum_version_minor = 1;
  

protected:
  void write_xml_body(oxstream&, const std::filesystem::path&,bool) const;
  void handle_tag(std::istream& infile, const XMLTag& tag); 

  std::vector<mag_vector_type> eigenvalues_;
  std::vector<EigenvectorMeasurements<value_type> > measurements_;

  std::vector<std::vector<std::pair<std::string,std::string> > > quantumnumbervalues_;
  // per sector, the value of every quantum number fixed in it, written to
  // /spectrum/sectors/n/sector (layout version 1.0, src/apps/diag/docs/output.md)
  std::vector<std::vector<std::pair<std::string,double> > > sector_labels_;

  // per sector, filled when SAVE_EIGENVECTORS is set: the basis states as
  // row-major [state][site] local-state indices and the eigenvectors as
  // row-major [eigenvector][state] coefficients
  std::vector<std::vector<int> > basis_states_;
  std::vector<std::vector<value_type> > eigenvectors_;
  // per sector, with EIGENVECTOR_FILES=sector: the absolute path of the file
  // holding its basis and eigenvectors, linked from the output file; empty
  // for a sector whose vectors are in basis_states_ and eigenvectors_
  std::vector<std::filesystem::path> sector_files_;
  // per sector, the file the vectors were written to while the run goes on;
  // save() renames it to sector_files_[i], so that an interrupted rerun does
  // not change the vectors an earlier result file links to
  mutable std::vector<std::filesystem::path> unsaved_sector_files_;

  // EIGENVECTOR_FILES=sector: one file per sector instead of the output file
  bool sector_files() const { return sector_files_mode_;}
  // writes the basis and eigenvectors of sector i to its own file next to the
  // task's input file and drops them from memory
  void write_sector_file(unsigned i);
  // writes the basis and eigenvectors of sector i to path/basis and path/eigenvectors
  void write_vectors(hdf5::archive & ar, std::string const & path, unsigned i) const;
  
  bool calc_vectors() const { return calc_averages() || print_vectors() || save_vectors();}
  bool print_vectors() const { return print_vectors_;}
  bool save_vectors() const { return save_vectors_;}
  bool measure_energy() const { return measure_energy_;}
  // the parameters define_parameters defined, read when the task is constructed
  const alps::params& settings() const { return settings_;}
  // NUMBER_EIGENVALUES, at most all n eigenvalues of a sector
  unsigned number_eigenvalues(std::size_t n) const;
private:

  const alps::params settings_;
  const bool print_vectors_;
  const bool save_vectors_;
  const bool measure_energy_;
  const bool sector_files_mode_;
  bool skipped_vectors_;
  bool missing_sector_files_;
  bool read_hdf5_;
};

template <class T, class G>
DiagTask<T,G>::DiagTask(const ProcessList& where , const std::filesystem::path& p, bool delay_construct,
                        void (*define_parameters)(alps::params&), const alps::params* settings)
    : scheduler::Task(where,p)
    , graph_helper<G>(this->get_parameters())
    , model_helper<>(this->get_parameters())
    , MeasurementOperators(this->get_parameters())
    , settings_(settings ? *settings : read_parameters(this->get_parameters(), define_parameters, true))
    , print_vectors_(settings_["PRINT_EIGENVECTORS"].template as<bool>())
    , save_vectors_(settings_["SAVE_EIGENVECTORS"].template as<bool>())
    , measure_energy_(settings_["MEASURE_ENERGY"].template as<bool>())
    , sector_files_mode_(settings_["EIGENVECTOR_FILES"].template as<std::string>() == "sector")
    , skipped_vectors_(false)
    , missing_sector_files_(false)
    , read_hdf5_(false)
{
  if (!delay_construct)
    this->construct();
}

template <class T, class G>
void DiagTask<T,G>::define_parameters(alps::params& parameters) {
  parameters.define<bool>("PRINT_EIGENVECTORS", false, "print the eigenvectors")
            .define<bool>("SAVE_EIGENVECTORS", false, "save the eigenvectors and their basis to the HDF5 output")
            .define<std::string>("EIGENVECTOR_FILES", "single", "where SAVE_EIGENVECTORS writes the eigenvectors: "
                                 "single (the output file) or sector (one file per sector, linked from the output file)")
            .define<bool>("MEASURE_ENERGY", true, "write the energy of each eigenstate");
  if (parameters.supplied("NUMBER_EIGENVALUES"))
    parameters.define<int>("NUMBER_EIGENVALUES", "number of eigenvalues per sector");
}

template <class T, class G>
alps::params DiagTask<T,G>::read_parameters(const Parameters& parms, void (*define_parameters)(alps::params&),
                                            bool stored) {
  Parameters checked(parms);
  if (stored && checked.defined("NUMBER_EIGENVALUES")) {
    std::string const value = checked["NUMBER_EIGENVALUES"];
    int n = 0;
    try {
      n = boost::lexical_cast<int>(value);
    }
    catch (boost::bad_lexical_cast&) {}
    if (n <= 0) {
      std::cerr << "Warning: ignoring NUMBER_EIGENVALUES = " << value
                << ", which is not a positive integer, and using all eigenvalues\n";
      checked.erase("NUMBER_EIGENVALUES");
    }
  }
  alps::params parameters = make_parameters_from_deprecated(checked);
  define_parameters(parameters);
  std::ostringstream errors;
  if (parameters.has_missing(errors))
    throw std::invalid_argument(errors.str());
  // define<unsigned> would accept -1
  if (parameters.exists("NUMBER_EIGENVALUES") && parameters["NUMBER_EIGENVALUES"].template as<int>() <= 0)
    throw std::invalid_argument("parameter 'NUMBER_EIGENVALUES' must be positive");
  if (parameters.exists("EIGENVECTOR_FILES")) {
    std::string const files = parameters["EIGENVECTOR_FILES"].template as<std::string>();
    if (files != "single" && files != "sector")
      throw std::invalid_argument("parameter 'EIGENVECTOR_FILES' must be single or sector, not '"
                                                   + files + "'");
  }
  return parameters;
}

template <class T, class G>
unsigned DiagTask<T,G>::number_eigenvalues(std::size_t n) const {
  return settings_.exists("NUMBER_EIGENVALUES")
    ? (std::min)(unsigned(settings_["NUMBER_EIGENVALUES"].template as<int>()), unsigned(n)) : unsigned(n);
}


template <class T, class G>
void DiagTask<T,G>::load(hdf5::archive & ar) {
  scheduler::Task::load(ar);
  bool const versioned = ar.is_data("/spectrum/version/major");
  if (versioned) {
    int major = 0;
    ar >> make_pvp("/spectrum/version/major", major);
    if (major > spectrum_version_major)
      throw std::runtime_error("the /spectrum layout of this file has version "
        + boost::lexical_cast<std::string>(major) + ", newer than this ALPS can read ("
        + boost::lexical_cast<std::string>(spectrum_version_major) + ")");
  }
  if (ar.is_group("/spectrum/sectors")) {
      std::vector<std::string> list = ar.list_children("/spectrum/sectors");
      measurements_.resize(list.size(),EigenvectorMeasurements<value_type>(*this));
      for (unsigned i=0; i<list.size();++i) {
        std::string sectorpath = "/spectrum/sectors/"+list[i];
        
        // read quantum numbers
        std::vector<std::pair<std::string,std::string> > qnvals;
        if (ar.is_group(sectorpath+"/quantumnumbers")) {
          std::vector<std::string> qnlist = ar.list_children(sectorpath+"/quantumnumbers");
          for (std::vector<std::string>::const_iterator it = qnlist.begin(); it != qnlist.end(); ++it) {
              std::string v;
              ar >> make_pvp(sectorpath+"/quantumnumbers/"+*it, v);
              qnvals.push_back(std::make_pair(*it,v));
          }
        }
        this->quantumnumbervalues_.push_back(qnvals);
        // files of the 3.1.0 layout have no labels, and a rewrite keeps them unversioned
        std::vector<std::pair<std::string,double> > labels;
        if (versioned && ar.is_group(sectorpath+"/sector")) {
          std::vector<std::string> names = ar.list_children(sectorpath+"/sector");
          for (std::vector<std::string>::const_iterator it = names.begin(); it != names.end(); ++it) {
            double v;
            ar >> make_pvp(sectorpath+"/sector/"+*it, v);
            labels.push_back(std::make_pair(hdf5_name_decode(*it), v));
          }
        }
        if (versioned)
          sector_labels_.push_back(labels);

        // read energies
        if (ar.is_data(sectorpath+"/energies")) {
          mag_vector_type evals_vector;
          ar >> make_pvp(sectorpath+"/energies", evals_vector);
          eigenvalues_.push_back(evals_vector);
        }
        // read measurements
          ar >> make_pvp(sectorpath,measurements_[i]);

        // vectors in a file of their own stay there: only the link is rewritten
        if (ar.is_data(sectorpath+"/file")) {
          std::string name;
          ar >> make_pvp(sectorpath+"/file", name);
          std::filesystem::path file(name);
          if (file.is_relative())
            file = std::filesystem::absolute(ar.get_filename()).parent_path() / file;
          // readers of the energies and measurements (fulldiag_evaluate) go on
          // without it; rewriting the file stops in save()
          if (!std::filesystem::exists(file) || !ar.is_group(sectorpath+"/eigenvectors")) {
            std::cerr << "Warning: the eigenvectors of sector " << list[i] << " of " << ar.get_filename()
                      << " are in " << file.string() << ", which is missing or cannot be read\n";
            missing_sector_files_ = true;
          }
          sector_files_.resize(i+1);
          sector_files_[i] = file;
        }
        // read eigenvectors; readers that always use double (fulldiag_evaluate,
        // convert2xml) skip the vectors of a complex run instead of failing
        else if (ar.is_group(sectorpath+"/eigenvectors")) {
          if (ar.is_complex(sectorpath+"/eigenvectors/values") == is_complex<value_type>::value) {
            basis_states_.resize(i+1);
            eigenvectors_.resize(i+1);
            ar >> make_pvp(sectorpath+"/basis/values", basis_states_[i]);
            ar >> make_pvp(sectorpath+"/eigenvectors/values", eigenvectors_[i]);
          }
          else
            skipped_vectors_ = true;
        }
      }
  }
  std::cerr << eigenvalues_.size() << " sectors\n";
  this->read_hdf5_ = true; // skip XML, once all is being read
}

template <class T, class G>
void DiagTask<T,G>::write_vectors(hdf5::archive & ar, std::string const & path, unsigned i) const {
  std::vector<std::size_t> shape(2);
  shape[1] = this->num_sites();
  shape[0] = shape[1] ? basis_states_[i].size()/shape[1] : 0;
  ar << make_pvp(path + "/basis/shape", shape);
  {
    // the basis repeats the same few local-state indices and compresses
    // about 30 times; the eigenvectors hardly compress and stay as they are
    struct deflate_guard {
      hdf5::archive& ar;
      int const previous;
      explicit deflate_guard(hdf5::archive& a) : ar(a), previous(a.get_deflate()) { ar.set_deflate(4); }
      ~deflate_guard() { ar.set_deflate(previous); }
    } guard(ar);
    ar << make_pvp(path + "/basis/values", basis_states_[i]);
  }
  shape[1] = shape[0];
  shape[0] = shape[1] ? eigenvectors_[i].size()/shape[1] : 0;
  ar << make_pvp(path + "/eigenvectors/shape", shape);
  ar << make_pvp(path + "/eigenvectors/values", eigenvectors_[i]);
}

template <class T, class G>
void DiagTask<T,G>::write_sector_file(unsigned i) {
  // next to the input file: parm.task1.in.xml gives parm.task1.sector0.h5
  std::string base = this->infilename.string();
  std::string const in = ".in.xml";
  if (base.size() > in.size() && base.compare(base.size() - in.size(), in.size(), in) == 0)
    base.erase(base.size() - in.size());
  else
    base = (this->infilename.parent_path() / this->infilename.stem()).string();
  std::filesystem::path file = std::filesystem::absolute(base + ".sector" + boost::lexical_cast<std::string>(i) + ".h5");
  std::filesystem::path unsaved = file.string() + ".part";
  std::filesystem::remove(unsaved);
  {
    hdf5::archive ar(unsaved.string(), "w");
    write_vectors(ar, "", i);
  }
  sector_files_.resize(i+1);
  sector_files_[i] = file;
  unsaved_sector_files_.resize(i+1);
  unsaved_sector_files_[i] = unsaved;
  std::vector<int>().swap(basis_states_[i]);
  std::vector<value_type>().swap(eigenvectors_[i]);
}

template <class T, class G>
void DiagTask<T,G>::save(hdf5::archive & ar) const {
  if (missing_sector_files_)
    throw std::runtime_error("the eigenvectors of some sectors of this result file are in "
      "sector files that are missing or cannot be read (see the warnings above); put them back next to "
      "the result file");
  if (skipped_vectors_)
    throw std::runtime_error("the eigenvectors in this result file are not of this task's "
      "type (real or complex); rewriting the file would drop them");
  scheduler::Task::save(ar);
  for (unsigned i=0;i<unsaved_sector_files_.size();++i)
    if (!unsaved_sector_files_[i].empty()) {
      std::filesystem::rename(unsaved_sector_files_[i], sector_files_[i]);
      unsaved_sector_files_[i].clear();
    }
  // the version names the layout documented in src/apps/diag/docs/output.md;
  // a file read from an older layout has no sector labels and keeps no version
  bool const labelled = !eigenvalues_.empty() && sector_labels_.size() == eigenvalues_.size();
  if (labelled) {
    ar << make_pvp("/spectrum/version/major", spectrum_version_major);
    ar << make_pvp("/spectrum/version/minor", spectrum_version_minor);
  }
  for (unsigned  i=0;i<eigenvalues_.size();++i) {
    std::string sectorpath = "/spectrum/sectors/" + boost::lexical_cast<std::string>(i);
    for (unsigned j=0;j<this->quantumnumbervalues_[i].size();++j)
      ar << make_pvp(sectorpath + "/quantumnumbers/" + this->quantumnumbervalues_[i][j].first,
                     this->quantumnumbervalues_[i][j].second);
    if (labelled)
      ar.create_group(sectorpath + "/sector");
    if (labelled)
      for (unsigned j=0;j<sector_labels_[i].size();++j)
        ar << make_pvp(sectorpath + "/sector/" + hdf5_name_encode(sector_labels_[i][j].first),
                       sector_labels_[i][j].second);
    ar << make_pvp(sectorpath + "/energies",eigenvalues_[i]);
    if (calc_averages() || measure_energy())
      ar << make_pvp(sectorpath,measurements_[i]);
    if (i < sector_files_.size() && !sector_files_[i].empty()) {
      // relative to the output file, which HDF5 searches first for the target
      std::filesystem::path dir = std::filesystem::absolute(ar.get_filename()).parent_path();
      std::filesystem::path file = sector_files_[i].lexically_relative(dir);
      if (file.empty())
        file = sector_files_[i];
      ar << make_pvp(sectorpath + "/file", file.string());
      ar.create_external_link(sectorpath + "/basis", file.string(), "/basis");
      ar.create_external_link(sectorpath + "/eigenvectors", file.string(), "/eigenvectors");
    }
    else if (i < eigenvectors_.size())
      write_vectors(ar, sectorpath, i);
  }
  if (!eigenvectors_.empty() || !sector_files_.empty()) {
    // the local states that the basis indices refer to, as in the dmrg MPS output
    std::vector<int> types;
    for (unsigned s = 0; s < this->num_sites(); ++s)
      types.push_back(this->site_type(s));
    ar << make_pvp("/spectrum/site_type", types);
    for (int type = 0; type <= alps::maximum_vertex_type(this->graph()); ++type) {
      alps::site_basis<short> b(this->site_basis(type));
      // the fermionic quantum numbers in the order of their modes within a site
      std::vector<std::string> fermions;
      for (std::size_t q = 0; q < this->site_basis(type).size(); ++q)
        if (this->site_basis(type)[q].fermionic())
          fermions.push_back(this->site_basis(type)[q].name());
      if (!fermions.empty())
        ar << make_pvp("/spectrum/fermion_order/" + boost::lexical_cast<std::string>(type), fermions);
      for (std::size_t q = 0; q < this->site_basis(type).size(); ++q) {
        std::vector<double> values;
        for (std::size_t s = 0; s < b.size(); ++s)
          values.push_back(b[s][q].to_double());
        ar << make_pvp("/spectrum/site_basis/" + boost::lexical_cast<std::string>(type) + "/"
                       + hdf5_name_encode(this->site_basis(type)[q].name()), values);
      }
    }
  }
}


template <class T, class G>
void DiagTask<T,G>::write_xml_body(oxstream& out, const std::filesystem::path& name,bool writeallxml) const
{
  if (writeallxml) {
    for (unsigned i=0;i<eigenvalues_.size();++i) {
      unsigned num_eigenvalues = number_eigenvalues(eigenvalues_[i].size());
      out << start_tag("EIGENVALUES") << attribute("number",num_eigenvalues);
      for (unsigned j=0;j<this->quantumnumbervalues_[i].size();++j)
        out << start_tag("QUANTUMNUMBER") << attribute("name",this->quantumnumbervalues_[i][j].first)
            << attribute("value",this->quantumnumbervalues_[i][j].second) << end_tag("QUANTUMNUMBER");
      for (unsigned j=0;j<num_eigenvalues;++j)
        out << eigenvalues_[i][j] << "\n";
      out << end_tag("EIGENVALUES");
    }

    if (calc_averages() || measure_energy()) {
      for (unsigned i=0;i<eigenvalues_.size();++i) {
         unsigned num_eigenvalues = number_eigenvalues(eigenvalues_[i].size());
        out << start_tag("EIGENSTATES") << attribute("number",num_eigenvalues);
        for (unsigned j=0;j<this->quantumnumbervalues_[i].size();++j)
          out << start_tag("QUANTUMNUMBER") << attribute("name",this->quantumnumbervalues_[i][j].first)
              << attribute("value",this->quantumnumbervalues_[i][j].second) << end_tag("QUANTUMNUMBER");
        for (unsigned j=0;j<num_eigenvalues;++j) {
          out << start_tag("EIGENSTATE") << attribute("number",j);
          measurements_[i].write_xml_one_vector(out,name,j);
          out << end_tag("EIGENSTATE");   
        }
        out << end_tag("EIGENSTATES");
      }
    }
  }
}
   
template <class T, class G>
void DiagTask<T,G>::handle_tag(std::istream& infile, const XMLTag& intag) 
{
  XMLTag tag(intag);
  
  // we don't need to read the XML file if the HDF-5 file has already been read
  if (this->read_hdf5_) {
     skip_element(infile,tag);
    return;
  }
  
  if (intag.type==XMLTag::SINGLE)
    return;
  if (intag.name=="EIGENVALUES") {
    // we don't need to read the XML file if the HDF-5 file has already been read

    std::vector<std::pair<std::string,std::string> > qnvals;
    std::vector<magnitude_type> evals;
    char c;
    infile >> c;
    while (c=='<' && infile) {
      infile.putback(c);
      tag=parse_tag(infile);
      if (tag.name=="QUANTUMNUMBER") {
        qnvals.push_back(std::make_pair(tag.attributes["name"],tag.attributes["value"]));
      }
      else if (tag.name=="/EIGENVALUES")
        return;
      skip_element(infile,tag);
      infile >> c;
    }
    do {
      infile.putback(c);
      magnitude_type ev;
      infile >> ev >> c;
      evals.push_back(ev);
    } while (c!='<' && infile);
    infile.putback(c);
    tag=parse_tag(infile);
    if (tag.name!="/EIGENVALUES")
      throw std::runtime_error("Encountered unexpected tag " + tag.name 
                                  + " while pasrsing <EIGENVALUES>\n");
    mag_vector_type evals_vector(evals.size());
    std::copy(evals.begin(),evals.end(),evals_vector.begin());
    eigenvalues_.push_back(evals_vector);
    this->quantumnumbervalues_.push_back(qnvals);
  }
  else if (intag.name=="EIGENSTATES") {
    measurements_.push_back(EigenvectorMeasurements<value_type>(*this));
    std::vector<std::pair<std::string,half_integer_type> > qnvals;
    XMLTag tag=parse_tag(infile);
    while (tag.name !="/EIGENSTATES") {
      if (tag.name=="QUANTUMNUMBER")
        skip_element(infile,tag);
      else if (tag.name=="EIGENSTATE") {
        if (tag.type != XMLTag::SINGLE) {
          tag = parse_tag(infile);
          tag = measurements_.rbegin()->handle_tag(infile,tag);
          if (tag.name!="/EIGENSTATE") 
            throw std::runtime_error("unexpected element " + tag.name + " inside <EIGENSTATE>");
        }
      }
      tag=parse_tag(infile);
    }
  }    
  else
    skip_element(infile,intag);
    
}

} } // name space scheduler

#endif // ALPS_SCHEDULER_DIAG_HPP

