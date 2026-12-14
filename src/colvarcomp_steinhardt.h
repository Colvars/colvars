// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Colvars component "steinhardtQ": global Steinhardt bond-order parameter Q_l of an atom
// group, with exact analytic gradients (see colvarcomp_steinhardt_kernel.h).

#ifndef COLVARCOMP_STEINHARDT_H
#define COLVARCOMP_STEINHARDT_H

#include <vector>

#include "colvar.h"
#include "colvarcomp.h"

class colvar::steinhardtQ
  : public colvar::cvc
{
protected:
  /// Atoms whose pair vectors define the bonds
  cvm::atom_group *atoms = nullptr;
  /// Spherical-harmonic degree l
  int degree = 0;
  /// Switching distance d0 of w(r) = 1/(1+(r/d0)^n)
  cvm::real r0 = 0.0;
  /// Even exponent n of the switching function
  int exponent = 12;
  /// Gradient buffers
  std::vector<cvm::real> gx_, gy_, gz_;
public:
  steinhardtQ(colvarmodule *cvmodule_in);
  virtual ~steinhardtQ() {}
  virtual int init(std::string const &conf);
  virtual void calc_value();
  virtual void calc_gradients();
};

#endif
