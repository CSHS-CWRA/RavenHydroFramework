/*----------------------------------------------------------------
  Raven Library Source Code
  Copyright (c) 2008-2026 the Raven Development Team
  ----------------------------------------------------------------
  class definitions:
  CmvBlowingSnow
  ----------------------------------------------------------------*/

#ifndef BLOWINGSNOW_H
#define BLOWINGSNOW_H

#include "RavenInclude.h"
#include "HydroProcessABC.h"
#include "Model.h"

///////////////////////////////////////////////////////////////////
/// \brief Techniques for modelling blowing snow
//
enum snowblower_type
{
  BLOWING_SIMPLE
};

///////////////////////////////////////////////////////////////////
/// \brief Calculates redistribution of snow through blowing
//
class CmvBlowingSnow: public CLateralExchangeProcessABC
{
private:/*------------------------------------------------------*/

  snowblower_type  _type;              ///< blowing snow algorithm type

public:/*-------------------------------------------------------*/
  //Constructors/destructors:
  CmvBlowingSnow(snowblower_type sub_type, CModel *pModel);
  ~CmvBlowingSnow();

  //inherited functions
  void Initialize();
  void GetRatesOfChange(const double              *state_vars,
                        const CHydroUnit  *pHRU,
                        const optStruct   &Options,
                        const time_struct &tt,
                        double      *rates) const;
  void ApplyConstraints(const double      *state_vars,
                        const CHydroUnit  *pHRU,
                        const optStruct   &Options,
                        const time_struct &tt,
                        double      *rates) const;

  void        GetParticipatingParamList   (string  *aP, class_type *aPC, int &nP) const;
  static void GetParticipatingStateVarList(snowblower_type stype,
                                           sv_type *aSV, int *aLev, int &nSV);

  void GetLateralExchange(const double * const *state_vars, //array of all SVs for all HRUs, [k][i]
                          const CHydroUnit * const *pHRUs,
                          const optStruct   &Options,
                          const time_struct &tt,
                                double      *exchange_rates) const;//purely virtual
};

#endif

