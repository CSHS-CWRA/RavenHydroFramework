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
/// \brief returns duration of the unit hydrograph [d] 
//
double CmvConvolution::UHDuration(const CHydroUnit *pHRU) const
{
  const surface_struct *S=pHRU->GetSurfaceProps();
  double max_time(0);
  if      (_type==CONVOL_GR4J_1 ){max_time=  S->GR4J_x4;}
  else if (_type==CONVOL_GR4J_2 ){max_time=2*S->GR4J_x4;}
  else if (_type==CONVOL_GAMMA  ){max_time=5*pow(S->gamma_shape ,0.6)/S->gamma_scale; } /*empirical estimate of tail, done in-house @UW*/
  else if (_type==CONVOL_GAMMA_2){max_time=5*pow(S->gamma_shape2,0.6)/S->gamma_scale2;}
  ExitGracefullyIf(max_time<=0.0,"CmvConvolution::UHDuration: negative or zero duration of unit hydrograph (bad GR4J_x4, or GAMMA_SHAPE/GAMMA_SCALE)",BAD_DATA);
  return max_time;
}

//////////////////////////////////////////////////////////////////
/// \brief generates unit hydrograph for the classic mode (one store per time step), returns array UH and size N
//
void   CmvConvolution::GenerateUnitHydrograph(const CHydroUnit *pHRU, const optStruct &Options, double *aUnitHydro, int &N) const
{
  //generates unit hydrograph based upon HRU parameters
  //(called every timestep because it is potentially different in every HRU)
  double tstep=Options.timestep;
  double max_time=UHDuration(pHRU);

  //size unit hydrograph array
  if ((!_truncWarned) && (MAX_CONVOL_STORES*tstep<max_time)){
    string warn="Convolution unit hydrograph has been truncated from "+to_string(max_time)+" days to "+to_string(MAX_CONVOL_STORES*tstep)+" days in HRU "+to_string(pHRU->GetHRUID())+". The maximum time history for convolution is currently "+to_string(MAX_CONVOL_STORES)+" time steps.";
    WriteWarning(warn.c_str(),Options.noisy);
    _truncWarned=true;
  }
  max_time=min(MAX_CONVOL_STORES*tstep,max_time); //must truncate

  N=(int)(ceil(max_time/tstep));
  if (N==0){N=1;}

  double sum=0;
  for (int n=0;n<N;n++)
  {
    aUnitHydro[n]=LocalCumulDist((n+1)*tstep,pHRU)-sum;
    sum+=aUnitHydro[n];
  }
  //if (!_smartmode){interval=1;                                 }
  //else            {interval=(int)(ceil(N/MAX_CONVOL_STORES))+1;}

  ExitGracefullyIf(sum==0.0,"CmvConvolution::GenerateUnitHydrograph: bad unit hydrograph constructed",RUNTIME_ERR);

  //correct to ensure that sum _aUnitHydro[m]=1.0
  for (int n=0;n<N;n++){aUnitHydro[n]/=sum;}

}
//////////////////////////////////////////////////////////////////
/// \brief smart mode: cumulative unit hydrograph and its prefix sums, cached by type parameters and time step
/// \details H[a] = fraction released before age a (time steps since the input; H[0]=0, H[N]=1);
///          P[a] = sum of H[j] for j<a, so that block averages of the unit hydrograph cost O(1)
//
const conv_kernel &CmvConvolution::GetKernel(const CHydroUnit *pHRU, const optStruct &Options) const
{
  double tstep=Options.timestep;
  const surface_struct *S=pHRU->GetSurfaceProps();

  vector<double> key;
  if      ((_type==CONVOL_GR4J_1) || (_type==CONVOL_GR4J_2)){key={S->GR4J_x4,0.0,tstep};}
  else if (_type==CONVOL_GAMMA_2)                           {key={S->gamma_shape2,S->gamma_scale2,tstep};}
  else                                                      {key={S->gamma_shape ,S->gamma_scale ,tstep};}
  map<vector<double>,conv_kernel>::const_iterator it=_kernels.find(key);
  if (it!=_kernels.end()){return it->second;}

  double max_time=UHDuration(pHRU);
  if ((!_truncWarned) && (BIGGEST_UH*tstep<max_time)){
    string warn="Convolution unit hydrograph has been truncated from "+to_string(max_time)+" days to "+to_string(BIGGEST_UH*tstep)+" days in HRU "+to_string(pHRU->GetHRUID())+". The maximum length of a unit hydrograph is currently "+to_string(BIGGEST_UH)+" time steps.";
    WriteWarning(warn.c_str(),Options.noisy);
    _truncWarned=true;
  }
  max_time=min(BIGGEST_UH*tstep,max_time); //must truncate

  conv_kernel K;
  K.N=max((int)(ceil(max_time/tstep)),1);
  K.H.assign(K.N+1,0.0);
  for (int a=1;a<=K.N;a++){K.H[a]=LocalCumulDist(a*tstep,pHRU);}
  ExitGracefullyIf(K.H[K.N]<=0.0,"CmvConvolution::GetKernel: bad unit hydrograph constructed",RUNTIME_ERR);
  for (int a=1;a<=K.N;a++){K.H[a]=min(K.H[a]/K.H[K.N],1.0);} //normalize: unit hydrograph sums to 1
  K.P.assign(K.N+2,0.0);
  for (int a=1;a<=K.N+1;a++){K.P[a]=K.P[a-1]+K.H[a-1];}
  return _kernels.insert(make_pair(key,K)).first->second;
}
//////////////////////////////////////////////////////////////////
/// \brief smart mode: H(a) and P(a)=sum of H(j) for j<a at any integer age a (H=0 before, H=1 after the hydrograph)
//
static double CumUH(const conv_kernel &k,const int a)
{
  if (a<=0  ){return 0.0;}
  if (a>=k.N){return 1.0;}
  return k.H[a];
}
static double SumCumUH(const conv_kernel &k,const int a)
{
  if (a<=0    ){return 0.0;}
  if (a<=k.N+1){return k.P[a];}
  return k.P[k.N+1]+(double)(a-k.N-1);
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
  if (!_smartmode) //potentially truncated - one store for each time step  
  {
     static double aUnitHydro[MAX_CONVOL_STORES];
     int N =0; //number of terms in Unit hydrograph
     GenerateUnitHydrograph(pHRU,Options,&aUnitHydro[0],N); //THIS IS SLOW!!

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
  else 
  {
    //Claude-generated smart mode option, contributed by N. Schuetze, cleaned by JRC
    //SMART MODE: each of the _nStores stores holds one store containing interval time steps of input history
    //CONV_STOR[0] is the open store. 
    //Inputs are assumed to be spread evenly over the interval steps of their store, so a store releases the
    //store-averaged unit hydrograph g(a)=(H(a+1)-H(a-interval+1))/interval at age a of its first input. 

    const conv_kernel &uh=GetKernel(pHRU,Options);

    const int interval=max(1,(int)(ceil((double)(uh.N)/(double)(_nStores-1)))); 

    int nshift;                                                              
    nshift=(int)(floor(state_vars[iFrom[2*_nStores+1]]+0.5))+1;     //CONV_INCREM
    nshift=max(1,min(nshift,interval));

    double newwater=max(TS_old-sum,0.0); //water added to convolution earlier this time step
    double released,r,q;

    //CONV_STOR[0]: the new water leaves with h(0)=H(1); the nshift-1 earlier inputs of the block have ages 1..nshift-1 time steps
    released=newwater*CumUH(uh,1);
    double older=S[0]-newwater;
    if ((nshift>1) && (older>0.0)){
      r=    (CumUH   (uh,nshift)-CumUH   (uh,1))/(nshift-1);
      q=1.0-(SumCumUH(uh,nshift)-SumCumUH(uh,1))/(nshift-1);
      if (q>REAL_SMALL){released+=older*min(r/q,1.0);}
      else             {released+=older;}
    }
    released=min(max(released,0.0),max(S[0],0.0));
    rates[1]=released/tstep;
    S[0]-=released;

    //CONV_STOR[>0]: first input of store i has age a=i*interval+nshift-1, its inputs have ages a-interval+1..a
    for (i=1; i<_nStores; i++)
     {
      if (S[i]<=0.0){continue;}
      int a=i*interval+nshift-1;
      r=    (CumUH   (uh,a+1)-CumUH   (uh,a-interval+1))/interval;
      q=1.0-(SumCumUH(uh,a+1)-SumCumUH(uh,a-interval+1))/interval;
      if (q>REAL_SMALL){released=S[i]*min(r/q,1.0);}//block past the end of the unit hydrograph: release the rest
      else             {released=S[i];}
      rates[i+1]=released/tstep;
      S[i]-=released;
    }

    //time shift convolution history
    if (nshift==interval){
      double move;
      for(i=_nStores-2; i>=0; i--)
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
 
    //update step counter of the open store (state nshift-1 -> nshift, or back to 0 after the shift)
    if (nshift==interval){rates[2*_nStores+1]=-((double)(nshift-1))/tstep;}
    else                 {rates[2*_nStores+1]=+1.0/tstep;}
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
