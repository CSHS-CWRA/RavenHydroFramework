/*----------------------------------------------------------------
Raven Library Source Code
Copyright (c) 2008-2024 the Raven Development Team
----------------------------------------------------------------*/
#include "LookupTable.h"

//////////////////////////////////////////////////////////////////
// Constructor/Destructor
//
CLookupTable::CLookupTable(string name, double* x, double* y, int N)
{
  _name=name;
  _aX=new double [N];
  _aY=new double [N];
  _nItems=N;
  for (int i = 0; i < _nItems; i++) {
    _aX[i]=x[i];
    _aY[i]=y[i];
  }
}
CLookupTable::~CLookupTable() {
  delete [] _aX;
  delete [] _aY;
}
//////////////////////////////////////////////////////////////////
// Accessors
//
string CLookupTable::GetName() const
{
  return _name;
}
double CLookupTable::GetValue(const double& x) const
{
  if (x==RAV_BLANK_DATA){return RAV_BLANK_DATA;}
  return InterpolateCurve(x,_aX,_aY,_nItems,false);
}
double CLookupTable::GetSlope(const double& x) const
{
  if (x==RAV_BLANK_DATA){return RAV_BLANK_DATA;}
  double dx=0.001*(_aX[_nItems-1]-_aX[0]);
  return (1.0/dx)*(InterpolateCurve(x+dx,_aX,_aY,_nItems,false)-InterpolateCurve(x,_aX,_aY,_nItems,false));
}

//////////////////////////////////////////////////////////////////
// Constructor/Destructor
//
C2DLookupTable::C2DLookupTable(string name, double *x, double *y, double **z, int N, int M)
{
  _nRows=N;
  _nCols=M;
  _aX=new double [_nRows];
  _aY=new double [_nCols];
  _aZ=new double*[_nRows];
  for (int i=0; i<_nRows;i++){
    _aZ[i]=new double [_nCols];
    _aX[i]=x[i];
    for (int j=0;j<_nCols;j++){
      _aZ[i][j]=z[i][j];
    }
  }
  for(int j=0;j<_nCols;j++) {
    _aY[j]=y[j];
  }
}
C2DLookupTable::~C2DLookupTable()
{
  delete [] _aX;
  delete [] _aY;
  for (int i=0; i<_nRows;i++){delete [] _aZ[i];} delete [] _aZ;
}

//////////////////////////////////////////////////////////////////
// Accessors
//
string C2DLookupTable::GetName() const
{
  return _name;
}
double C2DLookupTable::GetValue(const double& x, const double &y) const
{
  if (x==RAV_BLANK_DATA){return RAV_BLANK_DATA;}
  if (y==RAV_BLANK_DATA){return RAV_BLANK_DATA;}
  return InterpolateSurface(x,y,_aX,_aY,_aZ,_nRows,_nCols);
}

//////////////////////////////////////////////////////////////////
// interpolates from 2D lookup table after clamping inputs to provided domain 
//
double InterpolateSurface(const double &x,const double &y,
                          const double *aX,const double *aY,const double **aZ,
                          int nRows,int nCols)
{
    // Clamp coordinates to the rectangular domain
    double xc = x;
    double yc = y;

    if      (xc <= aX[0]      ){xc = aX[0];}
    else if (xc >= aX[nRows-1]){xc = aX[nRows-1];}
    if      (yc <= aY[0]      ){yc = aY[0];}
    else if (yc >= aY[nCols-1]){yc = aY[nCols-1];}

    // Find bracketing x indices
    int i;
    if (xc == aX[nRows - 1]) {
      i = nRows - 2;
    }
    else{
      i = 0;
      while (i < nRows - 2 && xc > aX[i+1]){ i++;}
    }

    // Find bracketing y indices
    int j;
    if (yc == aY[nCols - 1]) {
        j = nCols - 2;
    }
    else
    {
      j = 0;while (j < nCols - 2 && yc > aY[j + 1]){j++;}
    }

    // Corner coordinates
    const double x1 = aX[i  ];
    const double x2 = aX[i+1];
    const double y1 = aY[j  ];
    const double y2 = aY[j+1];

    // Corner values
    const double z11 = aZ[i  ][j  ];
    const double z21 = aZ[i+1][j  ];
    const double z12 = aZ[i  ][j+1];
    const double z22 = aZ[i+1][j+1];

    // Normalized interpolation coordinates (handles zero denominator)
    const double tx = (x2 > x1) ? (xc - x1) / (x2 - x1) : 0.0;
    const double ty = (y2 > y1) ? (yc - y1) / (y2 - y1) : 0.0;

    // Bilinear interpolation
    return (1.0 - tx) * (1.0 - ty) * z11 + tx * (1.0 - ty) * z21 +
           (1.0 - tx) * (ty      ) * z12 + tx * (ty      ) * z22;
}
