/*----------------------------------------------------------------
  Raven Library Source Code
  Copyright (c) 2008-2024 the Raven Development Team
  ----------------------------------------------------------------
  LookupTable.h
  ----------------------------------------------------------------*/
#ifndef LOOKUPTABLE_H
#define LOOKUPTABLE_H

#include "RavenInclude.h"

///////////////////////////////////////////////////////////////////
/// \brief Data abstraction for general lookup table y(x)
//
class CLookupTable
{
 private:
  string  _name;
  double *_aX;
  double *_aY;
  int     _nItems;

 public:
  CLookupTable(string name, double *x, double *y, int NM);
  ~CLookupTable();

  string GetName() const;
  double GetValue(const double &x) const;
  double GetSlope(const double &x) const;
};
///////////////////////////////////////////////////////////////////
/// \brief Data abstraction for general 2D lookup table z(x,y)
//
class C2DLookupTable
{
 private:
  string   _name;
  double  *_aX;
  double  *_aY;
  double **_aZ;
  int      _nRows;
  int      _nCols;

 public:
  C2DLookupTable(string name, double *x, double *y, double **z, int N, int M);
  ~C2DLookupTable();

  string GetName() const;
  double GetValue(const double &x, const double &y) const;
  //double GetXSlope(const double &x, const double &y) const;
  //double GetYSlope(const double &x, const double &y) const;
};
#endif
