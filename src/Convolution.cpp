/*----------------------------------------------------------------
  Raven Library Source Code
  Copyright (c) 2008-2026 the Raven Development Team
  ------------------------------------------------------------------
  Convolution (routing water through UH)
  ----------------------------------------------------------------*/

#include "HydroProcessABC.h"
#include "Convolution.h"

//////////////////////////////////////////////////////////////////
/// \brief static variable initialization
//
int  CmvConvolution::_nStores=MAX_CONVOL_STORES;
bool CmvConvolution::_smartmode=true;

/*****************************************************************
   Convolution Constructor/Destructor
------------------------------------------------------------------
*****************************************************************/

//////////////////////////////////////////////////////////////////
/// \brief Implementation of convolution constructor
/// \param absttype [in] Selected model of abstraction
/// \param pModel [in] pointer to model
/// \param conv_index [in] index of this convolution process
//
CmvConvolution::CmvConvolution(convolution_type type,
                               const int        to_index,
                               CModelABC       *pModel,
                               int              conv_index)
  :CHydroProcessABC(CONVOLVE, pModel)
{
  _type = type;
  _iTarget = to_index;
  _truncWarned=false;

  _nStores=MAX_CONVOL_STORES;
  int N=_nStores; //shorthand
  int inc=0;
  if (_smartmode){inc=1;}
  CHydroProcessABC::DynamicSpecifyConnections(2*N+1+inc);
  //for updating storage in unit 0
  iFrom[0] = pModel->GetStateVarIndex(CONV_STOR, 0  +conv_index*N);
  iTo  [0] = pModel->GetStateVarIndex(CONV_STOR, 0  +conv_index*N);

  for (int i=0; i<N; i++)
  {
    //for applying convolution
    iFrom[i+1] = pModel->GetStateVarIndex(CONV_STOR, i+conv_index*N);
    iTo  [i+1] = _iTarget;

    //for shifting storage history
    if (i < N-1){
      iFrom[N+i+1] = pModel->GetStateVarIndex(CONV_STOR, i  +conv_index*N);
      iTo  [N+i+1] = pModel->GetStateVarIndex(CONV_STOR, i+1+conv_index*N);
    }
  }
  //updating total convolution storage
  iFrom[2*N] = pModel->GetStateVarIndex(CONVOLUTION, conv_index);
  iTo  [2*N] = pModel->GetStateVarIndex(CONVOLUTION, conv_index);

  //updating increment
  if (_smartmode){
    iFrom[2*N+1] = pModel->GetStateVarIndex(CONV_INCREM, conv_index);
    iTo  [2*N+1] = pModel->GetStateVarIndex(CONV_INCREM, conv_index);
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Implementation of the default destructor
//
CmvConvolution::~CmvConvolution(){}

//////////////////////////////////////////////////////////////////
/// \brief Initializes convolution object
//
void   CmvConvolution::Initialize(){}

//////////////////////////////////////////////////////////////////
/// \brief unit S-hydrograph (cumulative hydrograph) for all options
//
double CmvConvolution::LocalCumulDist(const double& t, const CHydroUnit* pHRU) const
{
  if (_type==CONVOL_GR4J_1)
  {
    double x4=pHRU->GetSurfaceProps()->GR4J_x4;
    return min(pow(t/x4,2.5),1.0);
  }
  else if (_type==CONVOL_GR4J_2)
  {
    double x4=pHRU->GetSurfaceProps()->GR4J_x4;
    if      (t/x4<1.0){return 0.5*pow(t/x4,2.5);}
    else if (t/x4<2.0){return 1.0-0.5*pow(2-t/x4,2.5);}
    else              {return 1.0;}
  }
  else if(_type==CONVOL_GAMMA)
  {
    double beta =pHRU->GetSurfaceProps()->gamma_scale;
    double alpha=pHRU->GetSurfaceProps()->gamma_shape;
    return GammaCumDist(t,alpha,beta);
  }
  else if(_type==CONVOL_GAMMA_2){
    double beta =pHRU->GetSurfaceProps()->gamma_scale2;
    double alpha=pHRU->GetSurfaceProps()->gamma_shape2;
    return GammaCumDist(t,alpha,beta);
  }
  return 1.0;
}
//////////////////////////////////////////////////////////////////
/// \brief generates unit hydrograph, returns array UH and size N
//
void   CmvConvolution::GenerateUnitHydrograph(const CHydroUnit *pHRU, const optStruct &Options, double *aUnitHydro, int &interval, int &N) const
{
  //generates unit hydrograph based upon HRU parameters
  //(called every timestep because it is potentially different in every HRU)
  double tstep=Options.timestep;
  double max_time(0);

  if (_type==CONVOL_GR4J_1)
  {
    double x4=pHRU->GetSurfaceProps()->GR4J_x4;
    max_time=x4;
  }
  else if (_type==CONVOL_GR4J_2){
    double x4=pHRU->GetSurfaceProps()->GR4J_x4;
    max_time=2*x4;
  }
  else if(_type==CONVOL_GAMMA){
    double alpha=pHRU->GetSurfaceProps()->gamma_shape;
    double beta =pHRU->GetSurfaceProps()->gamma_scale;
    max_time=5*pow(alpha,0.6)/beta; /*empirical estimate of tail, done in-house @UW*/
  }
  else if(_type==CONVOL_GAMMA_2){
    double alpha=pHRU->GetSurfaceProps()->gamma_shape2;
    double beta =pHRU->GetSurfaceProps()->gamma_scale2;
    max_time=5*pow(alpha,0.6)/beta;
  }
  ExitGracefullyIf(max_time<=0.0,"CmvConvolution::GenerateUnitHydrograph: negative or zero duration of unit hydrograph (bad GR4J_x4, or GAMMA_SHAPE/GAMMA_SCALE)",BAD_DATA);

  //size unit hydrograph array
  if (!_smartmode){
    if ((!_truncWarned) && (MAX_CONVOL_STORES*tstep<max_time)){
      string warn="Convolution unit hydrograph has been truncated from "+to_string(max_time)+" days to "+to_string(MAX_CONVOL_STORES*tstep) +" days in HRU "+to_string(pHRU->GetHRUID())+". The maximum time history for convolution is currently +to_string(MAX_CONVOL_STORES)+ time steps.";
      WriteWarning(warn.c_str(),Options.noisy);
      _truncWarned=true;
    }
    max_time=min(MAX_CONVOL_STORES*tstep,max_time); //must truncate
  }
  else {
    if ((!_truncWarned) && (BIGGEST_UH*tstep<max_time)) {
      string warn="Convolution unit hydrograph has been truncated from "+to_string(max_time)+" days to "+to_string(MAX_CONVOL_STORES*tstep) +" days in HRU "+to_string(pHRU->GetHRUID())+". The maximum time history for convolution is currently +to_string(BIGGEST_UH)+ time steps.";
      WriteWarning(warn.c_str(),Options.noisy);
      _truncWarned=true;
    }
    max_time=min(BIGGEST_UH*tstep,max_time); //must truncate
  }
  N=(int)(ceil(max_time/tstep));
  if (N==0){N=1;}

  double sum=0;
  for (int n=0;n<N;n++)
  {
    aUnitHydro[n]=LocalCumulDist((n+1)*tstep,pHRU)-sum;
    sum+=aUnitHydro[n];
  }
  if (!_smartmode){interval=1;                                 }
  else            {interval=(int)(ceil(N/MAX_CONVOL_STORES))+1;}

  ExitGracefullyIf(sum==0.0,"CmvConvolution::GenerateUnitHydrograph: bad unit hydrograph constructed",RUNTIME_ERR);

  //correct to ensure that sum _aUnitHydro[m]=1.0
  for (int n=0;n<N;n++){aUnitHydro[n]/=sum;}

}

//////////////////////////////////////////////////////////////////
/// \brief Returns participating parameter list
///
/// \param *aP [out] array of parameter names needed for abstraction algorithm
/// \param *aPC [out] Class type (soil, vegetation, landuse or terrain) corresponding to each parameter
/// \param &nP [out] Number of parameters required by abstraction algorithm (size of aP[] and aPC[])
//
void CmvConvolution::GetParticipatingParamList(string  *aP , class_type *aPC , int &nP) const
{
  if ((_type==CONVOL_GR4J_1) || (_type==CONVOL_GR4J_2))
  {
    nP=1;
    aP[0]="GR4J_X4";                    aPC[0]=CLASS_LANDUSE;
  }
  else if (_type==CONVOL_GAMMA)
  {
    nP=2;
    aP[0]="GAMMA_SHAPE";                aPC[0]=CLASS_LANDUSE;
    aP[1]="GAMMA_SCALE";                aPC[1]=CLASS_LANDUSE;
  }
  else if(_type==CONVOL_GAMMA_2)
  {
    nP=2;
    aP[0]="GAMMA_SHAPE2";               aPC[0]=CLASS_LANDUSE;
    aP[1]="GAMMA_SCALE2";               aPC[1]=CLASS_LANDUSE;
  }
  else
  {
    ExitGracefully("CmvConvolution::GetParticipatingParamList: undefined convolution algorithm",BAD_DATA);
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Sets reference to participating state variable list
///
/// \param absttype [in] Selected abstraction model
/// \param *aSV [out] Reference to array of state variables needed by abstraction algorithm
/// \param *aLev [out] Array of levels of multilevel state variables (or DOESNT_EXIST of single level)
/// \param &nSV [out] Number of participating state variables (length of aSV and aLev arrays)
/// \param conv_index [in] Index of this convolution process in model (from CModel::_nConvVariables)
//
void CmvConvolution::GetParticipatingStateVarList(convolution_type absttype, sv_type *aSV, int *aLev, int &nSV, int conv_index)
{
  nSV = 0;
  for (int i=0;i<_nStores;i++)
  {
    aSV [nSV]=CONV_STOR; 
    aLev[nSV]=(conv_index*_nStores)+i;
    nSV++;
  }
  aSV [nSV]=CONVOLUTION;
  aLev[nSV]=conv_index;
  nSV++;
  if (_smartmode){
    aSV [nSV]=CONV_INCREM;
    aLev[nSV]=conv_index;
    nSV++;
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Returns rates of water loss to abstraction
//
/// \param *state_vars [in] Array of state variables in HRU
/// \param *pHRU [in] Reference to pertinent HRU
/// \param &Options [in] Global model options information
/// \param &tt [in] Current model time at which abstraction is to be calculated
/// \param *rates [out] rates[0]= rate of abstraction [mm/d]
//
void   CmvConvolution::GetRatesOfChange( const double      *state_vars,
                                         const CHydroUnit  *pHRU,
                                         const optStruct   &Options,
                                         const time_struct &tt,
                                               double      *rates) const
{
  int i;
  double TS_old;
  double tstep=Options.timestep;
  static double S         [MAX_CONVOL_STORES];
  static double aUnitHydro[BIGGEST_UH];
  int interval;
  int N =0; //number of terms in Unit hydrograph

  GenerateUnitHydrograph(pHRU,Options,&aUnitHydro[0],interval,N); //THIS IS SLOW!!

  //Calculate S[0] as change in convolution total storage
  TS_old=state_vars[iFrom[2*_nStores]]; //total storage after water added to convol stores earlier in process list
  double sum(0.0);
  for (i=0;i<_nStores;i++){
    S[i]=state_vars[iFrom[i+1]];
    sum+=S[i];
  }
  S[0]+=(TS_old-sum);
  rates[0]+=(TS_old-sum)/tstep;

  //amount of water added this time step to convol stores (added to first CONV_STOR)
  //sum is a proxy for the CONVOLUTION storage prior to addition

  //outflow from convolution storage
  double orig_storage_i;
  double sumrem;
  if (!_smartmode){ //potentially truncated - one store for each time step  
    //usually, we just would do Q=sum UH(n)*R(t-n), but we store depleted R (actual storage) rather than original inputs
    sumrem=1.0;
    for (i=0; i<N; i++)
    {
      if (sumrem<REAL_SMALL){orig_storage_i=0.0;}
      else                  {orig_storage_i=S[i]/sumrem;}
      rates[i+1]=aUnitHydro[i]*orig_storage_i/tstep; //water released to target store from internal store

      S[i]-=rates[i+1]*tstep;

      sumrem-=aUnitHydro[i];
    }//sumrem should ==0 at end, so should S[N-1]

    //time shift convolution history
    double move;
    for (i=N-2; i>=0; i--)
    {
      move=S[i];
      rates[_nStores+i+1]=move/tstep;
      S[i  ]-=move;
      S[i+1]+=move;
    }

    //update total convolution storage:
    double TS_new=0;
    for (i=0; i<N; i++){TS_new+=S[i];}
    rates[2*_nStores]=(TS_new-TS_old)/tstep;
  }
  else {
    //SMARTMODE - stores convolution water in interval*dt historical storages
    int iIncrem=pModel->GetStateVarIndex(CONV_INCREM);
    int nshift=(int)(state_vars[iIncrem])+1; //nshift goes from one to increment - current number of time steps in of CONV_STOR[0]

    sumrem=1.0;
    int n=0; //counter through UH
    for (i=0; i<_nStores; i++) // N can be as large as neeeded
    {
      if (sumrem<REAL_SMALL){orig_storage_i=0.0;}
      else                  {orig_storage_i=S[i]/sumrem;}
 
      //figure out index of store 
      if (n<nshift){
        for (int nn=0;nn<nshift;nn++){
          rates[i+1]+=aUnitHydro[n]*orig_storage_i/tstep; //water released to target store from internal store
          sumrem-=aUnitHydro[n];
          n++;
          if(nn==N) { break; } //end of hydrograph
        }
      }
      else {
        for (int nn=0; nn<interval;nn++){
          rates[i+1]+=aUnitHydro[n]*orig_storage_i/tstep; //water released to target store from internal store
          sumrem-=aUnitHydro[n];
          n++;
          if (nn==N){break;} //end of hydrograph
        }
      }
      S[i]-=rates[i+1]*tstep;
    }//sumrem should ==0 at end, so should S[N-1]

    //time shift convolution history
    if (nshift==interval){
      double move;
      for (i=_nStores-2; i>=0; i--)
      {
        move=S[i];
        rates[_nStores+i+1]=move/tstep;
        S[i  ]-=move;
        S[i+1]+=move;
      }
    }
    //update total convolution storage:
    double TS_new=0;
    for (i=0; i<_nStores; i++){TS_new+=S[i];}
    rates[2*_nStores]=(TS_new-TS_old)/tstep;

    //update nshift
    if (nshift==interval){
      //nshift=1;
      rates[2*_nStores+1]=-((double)(interval-1))/Options.timestep;
    }
    else {
      //nshift++;
      rates[2*_nStores+1]=+1.0/Options.timestep;
    }
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Corrects rates of change (*rates) returned from RatesOfChange function
/// \details Ensures that the rate of flow cannot drain "from" compartment over timestep.
///
/// \param *state_vars [in] Array of state variables in HRU
/// \param *pHRU [in] Reference to pertinent HRU
/// \param &Options [in] Global model options information
/// \param &tt [in] Current model time at which abstraction is to be calculated
/// \param *rates [out] rates[0]= rate of abstraction [mm/d]
//
void   CmvConvolution::ApplyConstraints(const double             *state_vars,
                                        const CHydroUnit *pHRU,
                                        const optStruct      &Options,
                                        const time_struct &tt,
                                        double     *rates) const
{
  //no constraints.
}
