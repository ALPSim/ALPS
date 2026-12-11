/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1994-2008 by Matthias Troyer <troyer@comp-phys.org>,
*                            Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */
#include <alps/parameter/parameters.h>
#include <alps/parameter/parameters_p.h>
#include <boost/foreach.hpp>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <streambuf>
#include <string>
#include <variant>

#include <alps/expression.h>

#include <alps/hdf5.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/utilities/vectorio.hpp>

namespace bs = boost::spirit::classic;

namespace alps {

void Parameters::push_back(const parameter_type& p, bool allow_overwrite)
{
  if (p.key().empty())
    boost::throw_exception(std::runtime_error("empty key"));
  if (defined(p.key())) {
    if (allow_overwrite)
      map_.find(p.key())->second->value() = p.value();
    else
      boost::throw_exception(std::runtime_error("duplicated parameter: " + p.key()));
  } else {
    list_.push_back(p);
    map_[p.key()] = --list_.end();
  }
}

Parameters& Parameters::operator<<(const Parameters& params)
{
  for (const_iterator it = params.begin(); it != params.end(); ++it)
    (*this) << *it;
  return *this;
}

void Parameters::copy_undefined(const Parameters& p)
{
  for (const_iterator it=p.begin();it!=p.end();++it)
    if (!defined(it->key()))
      push_back(*it);
}

void Parameters::read_xml(XMLTag tag, std::istream& xml,bool ignore_duplicates)
{
    if (tag.name!="PARAMETERS")
      boost::throw_exception(std::runtime_error("<PARAMETERS> element expected"));
    if (tag.type==XMLTag::SINGLE)
      return;
    tag = parse_tag(xml);
    while (tag.name!="/PARAMETERS") {
      if(tag.name!="PARAMETER")
        boost::throw_exception(std::runtime_error("<PARAMETER> element expected in <PARAMETERS>"));
      std::string name = tag.attributes["name"];
      if(name=="")
        boost::throw_exception(std::runtime_error("nonempty name attribute expected in <PARAMETER>"));
      push_back(name, parse_content(xml),ignore_duplicates);
      tag = parse_tag(xml);
      if(tag.name!="/PARAMETER")
        boost::throw_exception(std::runtime_error("</PARAMETER> expected at end of <PARAMETER> element"));
      tag = parse_tag(xml);
    }
}

void Parameters::extract_from_xml(std::istream& infile)
{
  XMLTag tag=alps::parse_tag(infile,true);
  std::string closingtag = "/"+tag.name;
  tag=parse_tag(infile,true);
  while (tag.name!="PARAMETERS" && tag.name != closingtag) {
    skip_element(infile,tag);
    tag=parse_tag(infile,true);
  }
  read_xml(tag,infile);
}

void Parameters::parse(std::istream& is, bool replace_env) {
  std::deque<char> buff;
  std::copy(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>(),
    std::back_inserter(buff));
  bs::parse_info<std::deque<char>::iterator> info = bs::parse(
    buff.begin(), buff.end(),
    ParametersParser(*this) >> bs::end_p,
    bs::blank_p | bs::comment_p("//") | bs::comment_p("/*", "*/"));

  /* // ST 2006.10.06: following in-situ version does not work with Intel C++ on IA64
  typedef bs::multi_pass<std::istreambuf_iterator<char> > iterator_t;
  iterator_t first = bs::make_multi_pass(std::istreambuf_iterator<char>(is));
  iterator_t last = bs::make_multi_pass(std::istreambuf_iterator<char>());
  bs::parse_info<iterator_t> info = bs::parse(
    first, last,
    ...
  */

  if (!info.full) {
    std::deque<char>::iterator itr = info.stop;
    std::string err = "parameter parse error at \"";
    for (int i = 0; itr != buff.end() && i < 32; ++itr, ++i)
      err += (*itr != '\n' ? *itr : ' ');
    boost::throw_exception(std::runtime_error(err + "\""));
  }
  if (replace_env) replace_envvar();
}

void Parameters::replace_envvar() {
  BOOST_FOREACH(Parameter& p, list_) p.replace_envvar();
}

namespace {

// Values that evaluate to a number become numbers; names, paths and
// symbolic expressions stay exactly as written.
std::variant<int, double, std::string> typed_value(const Parameters& parameters, const std::string& key) {
    std::string const text = boost::lexical_cast<std::string>(parameters[key]);
    if (text.find_first_not_of(" \t") != std::string::npos) {
        try {
            expression::ParameterEvaluator<double> eval(parameters,false);
            expression::Expression<double> expr(text);
            if (expr.can_evaluate(eval)) {
                double value = expr.value(eval);
                if (std::abs(value) <= std::numeric_limits<int>::max()
                    && numeric::is_zero(value - static_cast<double>(static_cast<int>(value))))
                    return static_cast<int>(value+ (value > 0 ? 0.25 : -0.25));
                return value;
            }
        } catch(...) {
        }
    }
    return text;
}

}

void Parameters::save(hdf5::archive & ar) const {
    // keys such as MEASURE_LOCAL[a/b] must not become nested groups
    for (const_iterator it = begin(); it != end(); ++it)
        std::visit([&](auto const& value) { ar << make_pvp(ar.encode_segment(it->key()), value); },
                   typed_value(*this, it->key()));
}
void Parameters::load(hdf5::archive & ar) {
  std::vector<std::string> list = ar.list_children(ar.get_context());

  for (std::vector<std::string>::const_iterator it = list.begin(); it != list.end(); ++it) {
    std::string v;
    if (ar.is_scalar(*it))
      ar >> make_pvp(*it, v);
    else if (ar.is_datatype<std::string>(*it)) {
      std::vector<std::string> values;
      ar >> make_pvp(*it, values);
      v = write_vector(values);
    } else {
      // vectors are held as the text read_vector reads
      std::vector<double> values;
      ar >> make_pvp(*it, values);
      v = write_vector(values);
    }
    operator[](ar.decode_segment(*it)) = v;
  }
}

//
// XML support
//

ParametersXMLHandler::ParametersXMLHandler(Parameters& p)
  : CompositeXMLHandler("PARAMETERS"), parameters_(p), parameter_(),
    handler_(parameter_)
{
  add_handler(handler_);
}

void ParametersXMLHandler::start_child(const std::string&,
                                       const XMLAttributes&,
                                       xml::tag_type type)
{ if (type == xml::element) parameter_ = Parameter(); }

void ParametersXMLHandler::end_child(const std::string&, xml::tag_type type)
{
  if (type == xml::element)
    parameters_.operator[](parameter_.key()) = parameter_.value();
}

} // namespace alps


namespace alps {

std::ostream& operator<<(std::ostream& os, const alps::Parameters& p)
{
  for (alps::Parameters::const_iterator it = p.begin(); it != p.end(); ++it)
    os << *it << "\n";
  return os;
}

} // end namespace alps
