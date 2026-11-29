/*----------------------------------------------------------------
  Raven Library Source Code
  Copyright (c) 2008-2026 the Raven Development Team
------------------------------------------------------------------
  Blowing Snow Model
----------------------------------------------------------------*/
#include "RavenInclude.h"
#include "HydroUnits.h"
#include "SubBasin.h"
#include "Model.h"
#include "BlowingSnow.h"
//////////////////////////////////////////////////////////////////
/// \brief Implementation of the prairie blowing snow constructor
//
CmvBlowingSnow::CmvBlowingSnow(snowblower_type sub_type, CModel *pModel)
  :CLateralExchangeProcessABC(BLOWING_SNOW, pModel)
{
  _type=sub_type;

  int iSWE          =pModel->GetStateVarIndex(SNOW);
  int iSnowDrift    =pModel->GetStateVarIndex(SNOW_DRIFT);// snow that is blowing
  int iSnowAvail    =pModel->GetStateVarIndex(SNOW_AVAIL);// snow that can blow 

  CHydroProcessABC::DynamicSpecifyConnections(2);//nConnections=6

  iFrom[0]=iSnowAvail;     iTo[0]=iSnowAvail;    //rates[0]: SNOW_AVAIL->SNOW_AVAIL
  iFrom[1]=iSWE;           iTo[1]=iSnowDrift;    //rates[5]: SNOW->SNOW_DRIFT (blowing snow)
}
///////////////////////////////////////////////////////////////////
/// \brief Implementation of the default destructor
//
CmvBlowingSnow::~CmvBlowingSnow(){}

///////////////////////////////////////////////////////////////////
/// \brief Function to initialize CmvBlowingSnow objects
//
void CmvBlowingSnow::Initialize()
{
  int nLatConn;
  int nHRUs_sub;

  //QA/QC /todo
  // shouldnt work if multilayer snow model
  // doesnt adjust snow depths or temperatures 

  int iDrift    =pModel->GetStateVarIndex(SNOW_DRIFT);  // snow that is blowing
  int iSWE      =pModel->GetStateVarIndex(SNOW);
  int iSnowAvail=pModel->GetStateVarIndex(SNOW_AVAIL);  // snow that can blow 

  //sift through all HRUs, determine total number of lateral connections
  //--------------------------------------------------
  nLatConn=0;
  for(int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    nHRUs_sub=_pModel->GetSubBasin(p)->GetNumHRUs();
    nLatConn+=(nHRUs_sub*nHRUs_sub); //all snow can drift from all HRUs to all HRUs
  }
  nLatConn+=2*_pModel->GetNumHRUs();//handles temperature and snow depth (HRU to self)
  DynamicSpecifyLatConnections(nLatConn);

  //specify from/to HRU indices (k) and state variable indices (i) for all connections
  //--------------------------------------------------
  int kto,kfrom;
  int q=0; //connections counter
  for(int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    for(int ks=0; ks<_pModel->GetSubBasin(p)->GetNumHRUs(); ks++)
    {
      kfrom=_pModel->GetSubBasin(p)->GetHRU(ks)->GetGlobalIndex();
      for(int kss=0; kss<_pModel->GetSubBasin(p)->GetNumHRUs(); kss++)
      {
        kto=_pModel->GetSubBasin(p)->GetHRU(kss)->GetGlobalIndex();
        _kFrom   [q]=kfrom;
        _kTo     [q]=kto;
        _iFromLat[q]=iDrift;
        _iToLat  [q]=iSWE;
        q++;
      }
    }
  }
}
//////////////////////////////////////////////////////////////////
/// \brief Returns participating parameter list
///
/// \param *aP [out] array of parameter names needed for baseflow algorithm
/// \param *aPC [out] Class type (soil, vegetation, landuse or terrain) corresponding to each parameter
/// \param &nP [out] Number of parameters required by baseflow algorithm (size of aP[] and aPC[])
//
void CmvBlowingSnow::GetParticipatingParamList(string *aP, class_type *aPC, int &nP) const
{
  nP=0;
  aP[nP]="MAX_HEIGHT";        aPC[nP]=CLASS_VEGETATION; nP++; //veg ht needed
  aP[nP]="RELATIVE_HT";       aPC[nP]=CLASS_VEGETATION; nP++;
  aP[nP]="SBSM_AGE_RATE";     aPC[nP]=CLASS_LANDUSE;    nP++;
  aP[nP]="SBSM_COMP_RATE";    aPC[nP]=CLASS_LANDUSE;    nP++;
}
//////////////////////////////////////////////////////////////////
/// \brief Returns participating state variable list
///
/// \param btype [in] algorithm type
/// \param *aSV [out] Array of state variable types needed by  algorithm
/// \param *aLev [out] Array of level of multilevel state variables (or DOESNT_EXIST, if single level)
/// \param &nSV [out] Number of state variables required by  algorithm (size of aSV[] and aLev[] arrays)
//
void CmvBlowingSnow::GetParticipatingStateVarList(snowblower_type stype,sv_type *aSV, int *aLev, int &nSV)
{
  nSV=3;
  aSV[0]=SNOW;          aLev[0]=DOESNT_EXIST;
  aSV[1]=SNOW_DRIFT;    aLev[1]=DOESNT_EXIST;
  aSV[2]=SNOW_AVAIL;    aLev[2]=DOESNT_EXIST;
}

//////////////////////////////////////////////////////////////////
/// \brief calculates change in available snow and blowing snow
/// \param *storage [in] Array of state variable values for this HRU
/// \param *pHRU [in] Reference to pertinent HRU
/// \param &Options [in] Global model options information
/// \param &tt [in] Specified point at time at which this accessing takes place
/// \param *rates [out] Rate of loss from baseflow [mm/d]
/// \param Options [in] model options structure
//
//
void CmvBlowingSnow::GetRatesOfChange(const double              *state_vars,
                                             const CHydroUnit  *pHRU,
                                             const optStruct   &Options,
                                             const time_struct &tt,
                                             double      *rates) const
{
  double Drift=0.0;   // [kg/m2] drift losses over time step
  double Subl=0.0;    // [kg/m2] sublimation losses over time step

  int iSWE      =pModel->GetStateVarIndex(SNOW);
  int iSnowAvail=pModel->GetStateVarIndex(SNOW_AVAIL);
  int iSnowLiq  =pModel->GetStateVarIndex(SNOW_LIQ);

  double SWE       =state_vars[iSWE];      // [mm]
  double snow_avail=state_vars[iSnowAvail];// [mm]
  double snow_liq  =state_vars[iSnowLiq];

  //Get forcings
  const force_struct *F=pHRU->GetForcingFunctions();
  double u =F->wind_vel;                                   // [m/s] wind velocity @ 2m
  double snowfall=F->snow_frac*F->precip;

  //Get parameters
  double veg_ht   =pHRU->GetVegVarProps()->height;          // [m] vegetation height
  double age_rate =pHRU->GetSurfaceProps()->SBSM_age_rate;  // [1/d]
  double comp_rate=pHRU->GetSurfaceProps()->SBSM_comp_rate;

  snow_avail-=age_rate*snow_avail*Options.timestep; //aging
  snow_avail-=comp_rate*SWE*Options.timestep;       //compression
  snow_avail+=snowfall*Options.timestep;            //all recent snow is available
 
  if (snow_liq>REAL_SMALL){snow_avail=0;} //ripe snow can't blow
  
  const double u_min=5;  //no blowing snow when wind speed below 5 m/s (perhaps this threshold should be lowered because this is mean daily speed)
  const double u_max=11; //threshold for blizzard warning
  SWE-=snow_avail*pow((u-u_min)/(u_max-u_min),2);

  rates[0]=(snow_avail-state_vars[iSnowAvail])/Options.timestep; //SNOW_AVAIL->SNOW_AVAIL
  rates[1]=(SWE       -state_vars[iSWE      ])/Options.timestep; //SNOW->SNOW_DRIFT

  return;
}

void CmvBlowingSnow::ApplyConstraints(const double      *state_vars,
                                             const CHydroUnit  *pHRU,
                                             const optStruct   &Options,
                                             const time_struct &tt,
                                             double      *rates) const
{
}


//////////////////////////////////////////////////////////////////
/// \brief returns lateral blowing snow exchange rates ([mm-m2/day])
/// \param **state_vars [in] 2D array of current state variables [nHRUs][nSVs]
/// \param **pHRUs [in] array of pointers to HRUs
/// \param &Options [in] Global model options information
/// \param &tt [in] Specified point at time at which this accessing takes place
/// \param *exchange_rates [out] Rate of loss from "from" compartment [mm-m2/day]
//
void CmvBlowingSnow::GetLateralExchange(const double * const     *state_vars, //array of all SVs for all HRUs, [k][i]
                                        const CHydroUnit * const *pHRUs,
                                        const optStruct          &Options,
                                        const time_struct        &tt,
                                              double             *exchange_rates) const
{
 
  int nHRUs     =_pModel->GetNumHRUs();
  int nSubBasins=_pModel->GetNumSubBasins();

  //model inputs/outputs
  int iDrift     =pModel->GetStateVarIndex(SNOW_DRIFT);
 

  int    k,kk;
  const CSubBasin *pBasin;
  double frac_to_k,area_kk,sum;
  double veg_ht,snowDepth;
  const double wt_exponent=2.0;
  const double max_ht=2.0;

  int q=0; //connections counter
  for(int p=0;p<nSubBasins;p++)
  {
    pBasin=_pModel->GetSubBasin(p);

    double *weight=new double [pBasin->GetNumHRUs()];
    sum=0;
    for(int nn=0;nn<pBasin->GetNumHRUs();nn++) //recipient HRUs
    {
      k=pBasin->GetHRU(nn)->GetGlobalIndex();
      snowDepth=pHRUs[k]->GetSnowDepth();
      veg_ht   =pHRUs[k]->GetVegVarProps()->height;

      //weights proportional to vegetation height above snow 
      weight[nn]=pow(min(max((veg_ht-snowDepth)/max_ht,0.0),1.0),wt_exponent)*pHRUs[k]->GetArea();
      sum+=weight[nn];
    }
    if (sum!=0)//no preferential blown snow - don't simulate it 
    {
      for(int nn=0;nn<pBasin->GetNumHRUs();nn++) //recipient HRUs
      {
        frac_to_k    =weight[nn]/sum; //based on height above vegetation ; sum frac_to_k =1.0

        //Redistribute subbasin snow drift and calculate modified snowpack properties in HRU
        //--------------------------------------------------------------------------------------------------
        for(int nnn=0;nnn<pBasin->GetNumHRUs();nnn++) //source HRUs
        {
          kk=pBasin->GetHRU(nnn)->GetGlobalIndex();
          area_kk =pHRUs[kk]->GetArea();
          exchange_rates[q]=(state_vars[kk][iDrift]*area_kk/Options.timestep)*frac_to_k; //rate of loss from kk Drift to k SWE, mm-m2/d 
          q++;
        }
      }
    }
    delete [] weight;
  }//end subbasin loop
}
