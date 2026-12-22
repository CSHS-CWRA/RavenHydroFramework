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

  CHydroProcessABC::DynamicSpecifyConnections(2);//nConnections=2

  iFrom[0]=iSnowAvail;     iTo[0]=iSnowAvail;    //rates[0]: SNOW_AVAIL->SNOW_AVAIL
  iFrom[1]=iSWE;           iTo[1]=iSnowDrift;    //rates[1]: SNOW->SNOW_DRIFT (blowing snow)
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
  DynamicSpecifyLatConnections(2*nLatConn); //for updating available snow after blowing

  //specify from/to HRU indices (k) and state variable indices (i) for all connections
  //--------------------------------------------------
  int kto,kfrom;
  int q=0; //connections counter
  for(int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    for(int ks=0; ks<_pModel->GetSubBasin(p)->GetNumHRUs(); ks++)
    {
      kto=_pModel->GetSubBasin(p)->GetHRU(ks)->GetGlobalIndex();
      for(int kss=0; kss<_pModel->GetSubBasin(p)->GetNumHRUs(); kss++)
      {
        kfrom=_pModel->GetSubBasin(p)->GetHRU(kss)->GetGlobalIndex();
        _kFrom   [q]=kfrom;
        _kTo     [q]=kto;
        _iFromLat[q]=iDrift;
        _iToLat  [q]=iSWE;
        q++;
      }
    }
  }
  for(int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    for(int ks=0; ks<_pModel->GetSubBasin(p)->GetNumHRUs(); ks++)
    {
      kto=_pModel->GetSubBasin(p)->GetHRU(ks)->GetGlobalIndex();
      for(int kss=0; kss<_pModel->GetSubBasin(p)->GetNumHRUs(); kss++)
      {
        kfrom=_pModel->GetSubBasin(p)->GetHRU(kss)->GetGlobalIndex();
        _kFrom   [q]=kfrom;
        _kTo     [q]=kto;
        _iFromLat[q]=iSnowAvail;
        _iToLat  [q]=iSnowAvail;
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

  snow_avail=max(snow_avail,0.0); //shouldnt be needed 
  SWE=max(SWE,0.0);

  //Get forcings
  const force_struct *F=pHRU->GetForcingFunctions();
  double u =F->wind_vel;                                   // [m/s] wind velocity @ 2m
  double snowfall=F->snow_frac*F->precip;

//debug
u=8.0;
  //Get parameters
  double veg_ht   =pHRU->GetVegVarProps()->height;              // [m] vegetation height
  double age_rate =pHRU->GetSurfaceProps()->SBSM_age_rate;      // [1/d]
  double comp_rate=pHRU->GetSurfaceProps()->SBSM_comp_rate*SWE; // [1/d]

  //blowing snow increases with new snowfall, decreases with age/depth/ripening
  snow_avail-=snow_avail*(1.0-exp(-age_rate *snow_avail*Options.timestep))/Options.timestep; //aging (linear analytic formulation)
  snow_avail-=snow_avail*(1.0-exp(-comp_rate*snow_avail*Options.timestep))/Options.timestep; //compression (linear analytic formulation)
  snow_avail+=snowfall*Options.timestep;            //all recent snow is available
 
  if (snow_liq>0.5){snow_avail=0;} //ripe snow can't blow
  snow_avail=min(snow_avail,SWE);
  
  const double u_min=5;  //no blowing snow when wind speed below 5 m/s (perhaps this threshold should be lowered because this is mean daily speed)
  const double u_max=11; //threshold for blizzard warning
  SWE-=snow_avail*pow(min(max((u-u_min)/(u_max-u_min),0.0),1.0),2); 

  rates[0]=(snow_avail-state_vars[iSnowAvail])/Options.timestep; //SNOW_AVAIL->SNOW_AVAIL
  rates[1]=-(SWE       -state_vars[iSWE      ]-SWE)/Options.timestep; //SNOW->SNOW_DRIFT

//cout<<pow(min(max((u-u_min)/(u_max-u_min),0.0),1.0),2)<<endl;
//int iSnoDrift  =pModel->GetStateVarIndex(SNOW_DRIFT);
//cout<<rates[1]<<" "<<SWE<<" "<<state_vars[iSWE      ]<<" "<<snow_avail<<" "<<state_vars[iSnowAvail]<<" "<<state_vars[iSnoDrift]<<endl;
//ExitGracefullyIf(rates[1]>REAL_SMALL,"oops",RUNTIME_ERR);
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
/// \brief returns lateral blowing snow exchange rates ([mm-km2/day])
/// \param **state_vars [in] 2D array of current state variables [nHRUs][nSVs]
/// \param **pHRUs [in] array of pointers to HRUs
/// \param &Options [in] Global model options information
/// \param &tt [in] Specified point at time at which this accessing takes place
/// \param *exchange_rates [out] Rate of loss from "from" compartment [mm-km2/day]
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
  double frac_to_k,Afrom,sum;
  double veg_ht,snowDepth;
  const double wt_exponent=2.0; //Not sure why
  const double max_ht=2000; //2m

  int nLatConn=0;
  int nHRUs_sub;
  for(int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    nHRUs_sub=_pModel->GetSubBasin(p)->GetNumHRUs();
    nLatConn+=(nHRUs_sub*nHRUs_sub); //all snow can drift from all HRUs to all HRUs
  }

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
      veg_ht   =pHRUs[k]->GetVegVarProps()->height*MM_PER_METER;

      //weights proportional to vegetation height above snow 
      weight[nn]=pow(min(max((veg_ht-snowDepth)/max_ht,0.0),1.0),wt_exponent)*pHRUs[k]->GetArea();
//weight[nn]=pHRUs[k]->GetArea();
      sum+=weight[nn];
    }
if (pBasin->GetID()==309009724){
for(int nn=0;nn<pBasin->GetNumHRUs();nn++) //recipient HRUs
{
  k=pBasin->GetHRU(nn)->GetGlobalIndex();
  snowDepth=pHRUs[k]->GetSnowDepth();
  veg_ht   =pHRUs[k]->GetVegVarProps()->height*MM_PER_METER;
  g_debug_vars[nn]=weight[nn];
  //g_debug_vars[nn]=(veg_ht-snowDepth);
}
g_debug_vars[pBasin->GetNumHRUs()]=sum;
}
    int q_self;
    double sum_fall;
    double eff=1.0; //weighting - if eff=0.0, all drift falls back to source, if eff=1.0, vegetation controls 
                    //eff should be proportional to 1/subbasin area (related to fetch?)
                    //NOTE: SHOULD ADD 0-1 EFFICIENCY TERM HERE INVERSELY SCALED TO SUBBASIN AREA - makes weights more even. 
                    //FOR REALLY LARGE BASIN, TRANSFER IS NEGLIGIBLE AND WEIGHTS RETURN TO SIMPLY AREA SCALING

    if ((sum!=0) && (eff!=0.0))//no preferential blown snow - everything buried
    {
      for(int nn=0;nn<pBasin->GetNumHRUs();nn++) //recipient HRUs
      {
        sum_fall=0;
        frac_to_k    =weight[nn]/sum; //based on height above vegetation ; sum frac_to_k =1.0
        //Redistribute subbasin snow drift and calculate modified snowpack properties in HRU
        //--------------------------------------------------------------------------------------------------
        for(int nnn=0;nnn<pBasin->GetNumHRUs();nnn++) //source HRUs
        {
          if (nnn==nn){q_self=q;}
          kk=pBasin->GetHRU(nnn)->GetGlobalIndex();
          Afrom =pHRUs[kk]->GetArea();
          exchange_rates[q]=eff*(state_vars[kk][iDrift]/Options.timestep)*Afrom*frac_to_k; //rate of loss from kk Drift to k SWE, mm-km2/d 
          sum_fall+=exchange_rates[q]/eff;
          exchange_rates[nLatConn+q]=eff*exchange_rates[q]; //changing available snow - decreases in source, increases in sink by drift amount, mm-km2/d 
          q++;
        }
        exchange_rates[q_self]+=(1.0-eff)*sum_fall; //snow drift falls on source
        exchange_rates[nLatConn+q_self]+=eff*exchange_rates[q_self];
      }
    }
    else{ //drift returns to its own HRU
      for(int nn=0;nn<pBasin->GetNumHRUs();nn++) //recipient HRUs
      {
        for(int nnn=0;nnn<pBasin->GetNumHRUs();nnn++) //source HRUs
        {
          if (nn==nnn){
            kk=pBasin->GetHRU(nnn)->GetGlobalIndex();
            Afrom =pHRUs[kk]->GetArea();
            exchange_rates[q]=state_vars[kk][iDrift]/Options.timestep*Afrom*1.0; //from k Drift to k SWE, mm-km2/d 
            exchange_rates[nLatConn+q]=0.0;
          }
          else{
            exchange_rates[q]=0.0;
            exchange_rates[nLatConn+q]=0.0;
          }
          q++;
        }
      }
    }
    delete [] weight;
  }//end subbasin loop
}
