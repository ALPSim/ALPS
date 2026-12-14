/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2009 by Matthias Troyer <troyer@comp-phys.org>,
*                       Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include "factory.h"
#include "abstractspinsim.h"

#include "spinsim.h"

#include "ising.h"
#include "on.h"
#include "potts.h"

void SpinFactory::print_copyright(std::ostream& out) const
{
  out << "Generic classical Monte Carlo program using local or cluster updates\n"
      << "  available from http://alps.comp-phys.org/\n"
      << "  copyright(c) 1999-2007 by Matthias Troyer <troyer@comp-phys.org>\n"
      << "                            Mathias Koerner <mkoerner@comp-phys.org>\n"
      << "\n";
}


alps::scheduler::MCSimulation* SpinFactory::make_task(
        const alps::ProcessList& w,
        const std::filesystem::path& fn) const
{
  return new alps::scheduler::MCSimulation(w,fn);
}

/** 
 * Returns the number of white-space separated elements in the string.
 *
 * \param str the string to be analyzed.
 */
int SpinFactory::countElements(const std::string& str) const
{
  int counter = 0;
  int pos = 0;
  if (str[0] == '\0') return 0;
  while (true) {
    while (str[pos] == ' ') pos++;
    if (str[pos] == '\0') return counter;
    counter++;
    while ((str[pos] !='\0') && (str[pos] != ' ')) pos++;
  }
}

/**
 * Returns the number of elements in the string with the largest number of elements.
 */
int SpinFactory::findDominantMatrixString(const alps::input::spinmc_model_parameters& input) const
{
  int count = 0;
  for (const std::string& matrix : input.matrices)
    count = (std::max)(count, countElements(matrix));

  return count;
}

// produceError stops with this error instead where D or J is not given.
static const std::string& required_text(const std::optional<std::string>& text, const std::string& name)
{
  if (!text)
    throw std::runtime_error("parameter " + name + " not defined");
  return *text;
}

/**
 * Outputs an error message and aborts the computation if an invalid number of
 * elements is provided in the input for a matrix parameter.
 */
void SpinFactory::produceError(const alps::input::spinmc_model_parameters& input) const
{
  std::cerr << "Invalid parameters given:\n"
            << "Cannot produce model " << input.model << " with strings "
            << required_text(input.anisotropy,"D") << " for D and " << required_text(input.coupling,"J")
            << " for J.\nAborting\n";
  boost::throw_exception(std::runtime_error("invalid parameters"));
  std::exit(-5);
}

/**
 * Creates a worker, according to the parameters. The type of the produced 
 * worker depends on the model given in the parameter file and on the number of
 * input elements for the matrix parameters. The chosen matrix type is the most
 * general one (over all matrix parameters) of all most specialized ones that
 *  are compatible with the user input.
 */
alps::scheduler::Worker* SpinFactory::make_worker(
        const alps::ProcessList& where,
        const alps::Parameters& parms,int node) const
{
  const alps::input::spinmc_model_parameters input = alps::input::read_spinmc_model_parameters(parms);
  int maxElemCount = findDominantMatrixString(input);
  if (input.model=="Ising")
    if (maxElemCount == 1) 
      return new SpinSim<IsingMoment,MIdMatrix<double,1> >(where,parms,node);
    else {
      produceError(input);
      return 0;
    }
  else if (input.model=="O(4)")
    return new SpinSim<ONMoment<4>,MIdMatrix<double,4> >(where,parms,node);
  else if (input.model=="Heisenberg")
    switch (maxElemCount) {
      case 1:
        return new SpinSim< ONMoment<3>, MIdMatrix<double,3> >(where, parms, node);
        break;
      case 3:
        return new SpinSim< ONMoment<3>, DiagMatrix<double,3> >(where, parms, node);
        break;
      case 6:
        return new SpinSim< ONMoment<3>, SquareMatrix<double,3> >(where, parms, node);
        break;
      case 9:
        return new SpinSim< ONMoment<3>, SquareMatrix<double,3> >(where, parms, node);
        break;
      default:
        produceError(input);
        return 0;
    }
  else if (input.model=="XY")
    switch (maxElemCount) {
      case 1:
        return new SpinSim< XYMoment, MIdMatrix<double,2> >(where, parms, node);
        break;
      case 2:
        return new SpinSim< XYMoment, DiagMatrix<double,2> >(where, parms, node);
        break;
      case 3:
        return new SpinSim< XYMoment, SquareMatrix<double,2> >(where, parms, node);
        break;
      case 4:
        return new SpinSim< XYMoment, SquareMatrix<double,2> >(where,parms,node);
        break;
      default:
        produceError(input);
        return 0;
    }
  
  else if (input.model=="Potts") {
    // the Potts field h favours color 0; with two numbers the first was silently ignored
    if (input.field && countElements(*input.field) != 1)
      boost::throw_exception(std::runtime_error(
        "The Potts model takes one value for h, the field on color 0; got h=\"" + *input.field + "\"."));
    switch (input.q) {
    case 3:
      return new SpinSim< PottsMoment<3>, MIdMatrix<double,2> >(where,parms,node);
    case 4:
      return new SpinSim< PottsMoment<4>, MIdMatrix<double,2> >(where,parms,node);
    case 10:
      return new SpinSim< PottsMoment<10>, MIdMatrix<double,2> >(where,parms,node);
    default:
      boost::throw_exception(std::runtime_error(std::to_string(input.q)
            + "-state Potts model not implemented in file factory.C"));
    }
  }
  else 
    boost::throw_exception(std::runtime_error(input.model
              + " model not implemented in file factory.C"));
  return 0;
}
