/*----------------------------------------------------------------
  Raven Library Source Code
  Copyright (c) 2008-2026 the Raven Development Team

  Uses lpsolve:
    https://lpsolve.sourceforge.net/5.5/
    Files from lp_solve_5.5.2.11_dev_win64.zip distribution
    under GNU Public License
  ----------------------------------------------------------------*/
#include "DemandOptimization.h"

void SummarizeExpression(const char **s, const int Len, expressionStruct* exp); //defined in DemandExpressionHandling.cpp
string DVTypeToString(dv_type t);
string expTypeToString(termtype &t);

//////////////////////////////////////////////////////////////////
/// \brief Implementation of the Demand optimization constructor
/// \details Creates empty instance of the demand optimization class
//
CDemandOptimizer::CDemandOptimizer(CModel *pMod)
{
  _pModel=pMod;

  _nDemands=0;
  _pDemands=NULL;
  _nReturns=0;

  _nDemandGroups=0;
  _pDemandGroups=NULL;

  _aDelivery=NULL;
  _aCumDelivery=NULL;
  _nReservoirs=0;
  _nEnabledSubBasins=0;
  _nEnviroFlowGoals=0;

  _aSBIndices=NULL;
  _aResIndices=NULL;
  _aDisableSDCurve=NULL;
  _aRevertToSDCurve=NULL;

  _nDecisionVars=0;
  _pDecisionVars=NULL;
  _nUserDecisionVars=0;
  _pUserDecisionVars=NULL;

  _nSlackVars=0;
  _aSlackValues=NULL;

  _nUserConstants=0;
  _aUserConstNames=NULL;
  _aUserConstants=NULL;

  _nWorkflowVars=0;
  _pWorkflowVars=NULL;

  _nUserTimeSeries=0;
  _pUserTimeSeries=NULL;

  _nUserLookupTables=0;
  _pUserLookupTables=NULL;
  _n2DUserLookupTables=0;
  _p2DUserLookupTables=NULL;

  _aUpstreamDemands=NULL;
  _aUpCount=NULL;

  _nHistoryItems=1;
  _aQhist=NULL;
  _aDhist=NULL;
  _aIhist=NULL;
  _ahhist=NULL;
  _aAhist=NULL;

  _nGoals=0;
  _pGoals=NULL;

  _do_debug_level=0;//no debugging

  _nSolverResiduals=0;
  _aSolverResiduals=NULL;
  _aSolverRowNames=NULL;

  _nNonLinVars=0;
  _pNonLinVars=NULL;
  _maxIterations=5;
  _iterTolerance=0.01;
  _relaxCoeff=1.0;
}
//////////////////////////////////////////////////////////////////
/// \brief Implementation of the Demand optimization destructor
//
CDemandOptimizer::~CDemandOptimizer()
{
  if (DESTRUCTOR_DEBUG){
    cout<<"DESTROYING DEMAND OPTIMIZER"<<endl;
  }
  for (int i=0;i<_nDecisionVars;      i++){delete _pDecisionVars[i];      }delete [] _pDecisionVars;
  for (int i=0;i<_nUserDecisionVars;  i++){                               }delete [] _pUserDecisionVars;
  for (int i=0;i<_nUserTimeSeries;    i++){delete _pUserTimeSeries[i];    }delete [] _pUserTimeSeries;
  for (int i=0;i<_nUserLookupTables;  i++){delete _pUserLookupTables[i];  }delete [] _pUserLookupTables;
  for (int i=0;i<_n2DUserLookupTables;i++){delete _p2DUserLookupTables[i];}delete [] _p2DUserLookupTables;
  for (int i=0;i<_nWorkflowVars;      i++){delete _pWorkflowVars[i];      }delete [] _pWorkflowVars;
  for (int i=0;i<_nDemandGroups;      i++){delete _pDemandGroups[i];      }delete [] _pDemandGroups;
  delete [] _pDemands; //just deletes pointers. objects deleted within subbasin/reservoir
  delete [] _aDisableSDCurve;
  delete [] _aRevertToSDCurve;

  if (_aUpstreamDemands!=NULL){
  for (int p=0;p<_pModel->GetNumSubBasins(); p++){delete [] _aUpstreamDemands[p]; } delete [] _aUpstreamDemands;
  }
  delete [] _aUpCount;

  for (int p = 0; p < _nEnabledSubBasins;p++){
    if (_aQhist!=NULL){
      delete [] _aQhist[p];
      delete [] _aDhist[p];
      delete [] _aIhist[p];
      delete [] _ahhist[p];
      delete [] _aAhist[p];
    }
  }
  delete [] _aQhist;
  delete [] _ahhist;
  delete [] _aAhist;
  delete [] _aDhist;
  delete [] _aIhist;
  delete [] _aUserConstants;
  delete [] _aUserConstNames;
  delete [] _aDelivery;
  delete [] _aCumDelivery;
  delete [] _aSlackValues;
  delete [] _aSBIndices;
  delete [] _aResIndices;
  delete [] _aSolverResiduals;
  delete [] _aSolverRowNames;
}
//////////////////////////////////////////////////////////////////
/// \brief gets demand index d from name
/// \params demand_tag [in] - demand ID value (e.g., '123') or Alias (e.g., 'FarmerBob' ) -WITHOUT !D or !D. start
/// \returns demand index d or DOESNT_EXIST if invalid dname
/// must be called after _aDemandIDs is populated in CDemandOptimizer::Initialize()
//
int CDemandOptimizer::GetDemandIndexFromName(const string demand_tag) const
{
  for (int d = 0; d < _nDemands; d++) {
    if      (s_to_ll(demand_tag.c_str())== _pDemands[d]->GetDemandID()){return d;}
    else if (demand_tag                 == _pDemands[d]->GetName()    ){return d;}
  }
  return DOESNT_EXIST;
}
//////////////////////////////////////////////////////////////////
/// \brief gets demand from index
//
CDemand* CDemandOptimizer::GetWaterDemand(const int d)
{
  return _pDemands[d];
}
//////////////////////////////////////////////////////////////////
/// \brief gets number of enabled water demands
//
int CDemandOptimizer::GetNumWaterDemands() const
{
  return _nDemands;
}
//////////////////////////////////////////////////////////////////
/// \brief gets demand group from index
//
CDemandGroup* CDemandOptimizer::GetDemandGroup(const int ii)
{
  return _pDemandGroups[ii];
}
//////////////////////////////////////////////////////////////////
/// \brief gets demand group from name, or NULL if invalid name
//
CDemandGroup* CDemandOptimizer::GetDemandGroupFromName(const string name)
{
  for (int ii=0;ii<_nDemandGroups;ii++){
    if (_pDemandGroups[ii]->GetName() == name) {
      return _pDemandGroups[ii];
    }
  }
  return NULL;
}
//////////////////////////////////////////////////////////////////
/// \brief gets demand group from index
//
int CDemandOptimizer::GetNumDemandGroups() const
{
  return _nDemandGroups;
}
//////////////////////////////////////////////////////////////////
/// \brief returns debug level
//
int CDemandOptimizer::GetDebugLevel() const
{
  return _do_debug_level;
}

//////////////////////////////////////////////////////////////////
// \brief returns true if time series with specified name 'TSname' exists, false otherwise
// \params TSname [in] - name to be checked
//
bool CDemandOptimizer::UserTimeSeriesExists(string TSname) const
{
  for (int i = 0; i < _nUserTimeSeries; i++) {
    if (_pUserTimeSeries[i]->GetName()==TSname){return true;}
  }
  return false;
}

//////////////////////////////////////////////////////////////////
/// \brief sets history length
/// \params n [in] - number of timesteps in history
//
void CDemandOptimizer::SetHistoryLength(const int n)
{
  _nHistoryItems=n;
}

//////////////////////////////////////////////////////////////////
/// \brief sets debug level
/// \params lev [in] -level
//
void CDemandOptimizer::SetDebugLevel(const int val)
{
  _do_debug_level=val;
}

//////////////////////////////////////////////////////////////////
/// \brief sets maximum iterations
/// \params Nmax [in] -max iterations
//
void   CDemandOptimizer::SetMaxIterations      (const int Nmax    )
{
  _maxIterations=Nmax;
}

//////////////////////////////////////////////////////////////////
/// \brief sets nonlinear solver tolerance
/// \params tol [in] - tolerance, as ratio dX/X
//
void   CDemandOptimizer::SetSolverTolerance    (const double tol  )
{
  _iterTolerance=tol;
}

//////////////////////////////////////////////////////////////////
/// \brief sets relaxation coefficient
/// \params relax [in] - relaxation coefficient
//
void   CDemandOptimizer::SetRelaxationCoeff    (const double relax)
{
  _relaxCoeff=relax;
}
//////////////////////////////////////////////////////////////////
/// \brief sets workflow variable
/// \params var_name [in] - workflow var name
/// \params val [in] - workflow var value
/// \notes - called while parsing .rvc file
//
void CDemandOptimizer::SetWorkflowVariable     (const string var_name, const double &val)
{
  for (int i=0; i<_nWorkflowVars; i++){
    if (_pWorkflowVars[i]->name==var_name){_pWorkflowVars[i]->current_val=val; return;}
  }
  WriteWarning("CDemandOptimizer::SetWorkflowVariable: unknown workflow variable in .rvc file ",true);
}
//////////////////////////////////////////////////////////////////
/// \brief sets workflow variable
/// \params var_code [in] - history value code - Q, I, h, or A
/// \params p [in] - global subbasin index
/// \params i [in] - history index
/// \params val [in] - history value
/// \notes - called while parsing .rvc file; throws no warnings, only updates valid contents
//
void CDemandOptimizer::SetHistoryVariable      (const char var_code, const int p, const int i, const double &val)
{
  if ((p<0) || (p>=_pModel->GetNumSubBasins())){return;}
  if ((i<0) || (i>=_nHistoryItems)){return;}
  if (_aSBIndices[p]==DOESNT_EXIST){return;}
  if      (var_code=='Q'){_aQhist[_aSBIndices[p]][i]=val;}
  else if (var_code=='I'){_aIhist[_aSBIndices[p]][i]=val;}
  else if (var_code=='h'){_ahhist[_aSBIndices[p]][i]=val;}
  else if (var_code=='A'){_aAhist[_aSBIndices[p]][i]=val;}
}

//////////////////////////////////////////////////////////////////
/// \brief assigns a demand 'unrestricted' status, meaning it wont be considered when applying environmental min flow constraints
/// \params dname [in] - name of demand
//
void   CDemandOptimizer::SetDemandAsUnrestricted(const string dname)
{
  int d = GetDemandIndexFromName(dname);
  if (d!=DOESNT_EXIST){
    _pDemands[d]->SetAsUnrestricted();
  }
  else{
    string warn = "CDemandOptimizer::SetDemandAsUnrestricted: invalid or disabled demand name " + dname +" provided in : DemandIsUnrestricted command. This will be ignored ";
    WriteWarning(warn,true);
  }
}
//////////////////////////////////////////////////////////////////
/// \brief sets demand penalty for demand dname
//
void CDemandOptimizer::SetDemandPenalty(const string dname, const double& pen)
{
  ExitGracefullyIf(pen<0,"CDemandOptimizer::SetDemandPenalty: demand penalties must be greater or equal to zero",BAD_DATA_WARN);
  int d=GetDemandIndexFromName(dname);
  if (d!=DOESNT_EXIST){
    _pDemands[d]->SetDemandPenalty(pen);
  }
  else {
    string warn = "CDemandOptimizer::SetDemandPenalty: invalid or disabled demand name " + dname +" provided in : DemandPenalty command. This will be ignored ";
    WriteWarning(warn,true);
  }
}
//////////////////////////////////////////////////////////////////
/// \brief date at which cumulative delivery is rebooted to zero (usually winter date)
/// \params julian_date [in] reboot date
/// \params demandID [in] demand identifier (e.g., 'D123')
/// only called from ParseManagementFile()
//
void CDemandOptimizer::SetCumulativeDate(const int julian_date, const string demandID)
{
  int d=GetDemandIndexFromName(demandID);
  if (d!=DOESNT_EXIST){
    _pDemands[d]->SetCumulDeliveryDate(julian_date);
  }
  else{
    WriteWarning("DemandOptimization::SetCumulativeDate: invalid or disabled demand ID in :DemandResetDate command",true);
  }
}

//////////////////////////////////////////////////////////////////
/// \brief adds demand group to array of demand groups
/// \params groupname [in] - user-specified demand group name
//
void   CDemandOptimizer::AddDemandGroup(const string groupname)
{
  CDemandGroup *pDG=new CDemandGroup(groupname,_nDemandGroups);

  if (!DynArrayAppend((void**&)(_pDemandGroups),(void*)(pDG),_nDemandGroups)){
   ExitGracefully("CDemandOptimizer::AddDemandGroup: adding NULL DG",BAD_DATA);}
}

//////////////////////////////////////////////////////////////////
/// \brief adds demand ONLY if subbasin associated with demand is enabled, otherwise tosses out.
/// \params pDem [in] - pointer to demand object
//
void  CDemandOptimizer::AddWaterDemand(CDemand* pDem)
{
  long long SBID=pDem->GetSubBasinID();
  if (_pModel->GetSubBasinByID(SBID)->IsEnabled())
  {
    if (!DynArrayAppend((void**&)(_pDemands),(void*)(pDem),_nDemands)){
     ExitGracefully("CDemandOptimizer::AddDemandGroup: adding NULL DG",BAD_DATA);}
  }
  else{
    delete pDem;
  }
}

//////////////////////////////////////////////////////////////////
/// \brief adds decision variable structure to _pDecisionVars member aarray
/// \params pDV [in] - user-specified decision variable to be added
//
void CDemandOptimizer::AddDecisionVar(const decision_var* pDV)
{
  if (VariableNameExists(pDV->name) && (pDV->dvar_type!=DV_USER)) { //otherwise, captures self when user vars added to master list
    string warn="CDemandOptimizer::AddDecisionVar: decision variable name "+pDV->name+" is already in use.";
    ExitGracefully(warn.c_str(),BAD_DATA_WARN);
  }

  if (!DynArrayAppend((void**&)(_pDecisionVars),(void*)(pDV),_nDecisionVars)){
    ExitGracefully("CDemandOptimizer::AddDecisionVar: adding NULL DV",BAD_DATA);}

}
//////////////////////////////////////////////////////////////////
/// \brief adds USER decision variable structure to _pUserDecisionVars member aarray (later added to _pDecisionVars array in RVM initialize)
/// \params pDV [in] - user-specified decision variable to be added
//
void CDemandOptimizer::AddUserDecisionVar(const decision_var* pDV)
{
  if (VariableNameExists(pDV->name)) {
    string warn="CDemandOptimizer::AddUserDecisionVar: decision variable name "+pDV->name+" is already in use.";
    ExitGracefully(warn.c_str(),BAD_DATA_WARN);
  }
  if (!DynArrayAppend((void**&)(_pUserDecisionVars),(void*)(pDV),_nUserDecisionVars)){
    ExitGracefully("CDemandOptimizer::AddUserDecisionVar: adding NULL DV",BAD_DATA);}
}

//////////////////////////////////////////////////////////////////
/// \brief disables stage discharge curve handling for reservoir in subbasin p
//
void CDemandOptimizer::OverrideSDCurve(const int p)
{
  _aDisableSDCurve[p]=true;
}
//////////////////////////////////////////////////////////////////
/// \brief sets bounds for user specified decision variable
//
void CDemandOptimizer::SetUserDecisionVarBounds(const string name, const double& min, const double& max)
{
  for (int i = 0; i < _nUserDecisionVars; i++) {
    if (_pUserDecisionVars[i]->name==name){
      _pUserDecisionVars[i]->min=min;
      _pUserDecisionVars[i]->max=max;
      return;
    }
  }
  string warn = "SetUserDecisionVarBounds: invalid decision variable name (" + name + "): must declare or define before use";
  WriteWarning(warn.c_str(),_pModel->GetOptStruct()->noisy);
}

//////////////////////////////////////////////////////////////////
/// \brief adds user constants
//
void CDemandOptimizer::AddUserConstant(const string name, const double& val)
{
  if (VariableNameExists(name)) {
    string warn="CDemandOptimizer::AddUserConstant: variable name "+name+" is already in use.";
    ExitGracefully(warn.c_str(),BAD_DATA_WARN);
  }

  string *tmp  = new string[_nUserConstants+1];
  double *tmp2 = new double[_nUserConstants+1];
  for (int i=0;i<_nUserConstants;i++){
    tmp [i] = _aUserConstNames[i];
    tmp2[i] = _aUserConstants [i];
  }
  tmp [_nUserConstants]=name;
  tmp2[_nUserConstants]=val;
  _nUserConstants++;
  delete[] _aUserConstNames;
  delete[] _aUserConstants;
  _aUserConstNames=tmp;
  _aUserConstants=tmp2;
}
//////////////////////////////////////////////////////////////////
/// \brief adds nonlinearvariable
//
void CDemandOptimizer::AddNonLinVariable(const string name, const string targetDV)
{
  if (name[0]!='?'){
    ExitGracefully("CDemandOptimizer::AddNonLinVariable: non-linear variable must start with ? character",BAD_DATA_WARN);
    return;
  }
  nonlin_var *pNonLinVar=new nonlin_var(name,targetDV);

  if(!DynArrayAppend((void**&)(_pNonLinVars),(void*)(pNonLinVar),_nNonLinVars)) {
    ExitGracefully("CDemandOptimizer::AddNonLinVariable: adding NULL source",BAD_DATA);
  }
}
//////////////////////////////////////////////////////////////////
/// \brief adds workflow variable
//
void   CDemandOptimizer::AddWorkflowVariable(const workflowVar *pWV)
{
  if (VariableNameExists(pWV->name)) {
    string warn="CDemandOptimizer::AddWorkflowVariable: variable name "+pWV->name+" already exists.";
    ExitGracefully(warn.c_str(),BAD_DATA_WARN);
  }
  else{
    if (!DynArrayAppend((void**&)(_pWorkflowVars),(void*)(pWV),_nWorkflowVars)){
     ExitGracefully("CDemandOptimizer::AddWorkflowVariable: adding NULL Workflow Variable",BAD_DATA);}
  }
}
//////////////////////////////////////////////////////////////////
/// \brief adds user time series
//
void CDemandOptimizer::AddUserTimeSeries(const CTimeSeries *pTS)
{
  if (!DynArrayAppend((void**&)(_pUserTimeSeries),(void*)(pTS),_nUserTimeSeries)){
   ExitGracefully("CDemandOptimizer::AddUserTimeSeries: adding NULL time series",BAD_DATA);}
}

//////////////////////////////////////////////////////////////////
/// \brief adds user lookup table
//
void CDemandOptimizer::AddUserLookupTable(const CLookupTable *pLUT)
{
  if (!DynArrayAppend((void**&)(_pUserLookupTables),(void*)(pLUT),_nUserLookupTables)){
   ExitGracefully("CDemandOptimizer::AddUserLookupTable: adding NULL lookup table",BAD_DATA);}
}
//////////////////////////////////////////////////////////////////
/// \brief adds 2D user lookup table
//
void CDemandOptimizer::Add2DUserLookupTable(const C2DLookupTable *pLUT)
{
  if (!DynArrayAppend((void**&)(_p2DUserLookupTables),(void*)(pLUT),_n2DUserLookupTables)){
   ExitGracefully("CDemandOptimizer::Add2DUserLookupTable: adding NULL 2D lookup table",BAD_DATA);}
}
//////////////////////////////////////////////////////////////////
/// \brief adds decision variable constraint OR goal to _pGoals member array
/// \param pGoal [in] - goal/constraint structure
///
void CDemandOptimizer::AddGoalOrConstraint(const managementGoal *pGoal)
{
  if (!DynArrayAppend((void**&)(_pGoals),(void*)(pGoal),_nGoals)){
   ExitGracefully("CDemandOptimizer::AddConstraint: adding NULL goal or constraint",BAD_DATA);}
}

//////////////////////////////////////////////////////////////////
/// \brief returns true if variable name is already in use
//
bool CDemandOptimizer::VariableNameExists(const string &name) const
{
  for (int i = 0; i < _nWorkflowVars; i++) {
    if (_pWorkflowVars[i]->name==name){return true;}
  }
  for (int i=0; i<_nDecisionVars; i++){
    if (_pDecisionVars[i]->name==name){return true;}
  }
  for (int i=0; i<_nUserDecisionVars; i++){//not yet in _pDecisionVars when called
    if (_pUserDecisionVars[i]->name==name){return true;}
  }
  for (int i = 0; i < _nUserConstants; i++) {
    if (_aUserConstNames[i]==name){return true;}
  }

  if (GetUnitConversion(name)!=RAV_BLANK_DATA){return true;}

  return false;
}

//////////////////////////////////////////////////////////////////
/// \brief Initializes Demand optimization instance
/// \notes to be called after .rvh file read and subbasin network initialization, but prior to reading .rvm file
/// \params pModel [in] - pointer to model
/// \params Options  [in] - model options structure
//
void CDemandOptimizer::Initialize(CModel* pModel, const optStruct& Options)
{
#ifndef _LPSOLVE_
  ExitGracefully("Demand optimization requires compilation with lpsolve library.",RUNTIME_ERR);
#endif
  int           p;
  string        name;
  CSubBasin    *pSB;
  decision_var *pDV;

  // Catalogue enabled basins/reservoirs - populate _aSBindices, _aResIndices
  //------------------------------------------------------------------
  _nEnabledSubBasins=0;
  _nReservoirs      =0;
  _aSBIndices  = new int[pModel->GetNumSubBasins()];
  _aResIndices = new int[pModel->GetNumSubBasins()];
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    _aSBIndices [p]=DOESNT_EXIST;
    _aResIndices[p]=DOESNT_EXIST;
    if (pSB->IsEnabled()){
      _aSBIndices[p]=_nEnabledSubBasins;
      _nEnabledSubBasins++;
      if (pSB->GetReservoir()!=NULL){
        _aResIndices[p]=_nReservoirs;
        _nReservoirs++;
      }
    }
  }

  // Populate ordered decision variable array _pDecisionVars[]
  //  This order has to be maintained because of how the decision variables are indexed (consistent with GetDVColumnInd())
  //  subbasin outflows -> reservoir outflows -> reservoir stages -> delivered demand -> user-specified DVs -> slack variables
  //  demand variables added in InitializeDemands
  //  user and slack variables added in InitalizePostRVM
  //------------------------------------------------------------------
  // add subbasin outflow DVs
  int SB_count=0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){name="I"+to_string(pSB->GetID());} //special case - inflow to reservoir is internally used only
      else                          {name="Q"+to_string(pSB->GetID());}
      pDV=new decision_var(name,p,DV_QOUT,SB_count);
      AddDecisionVar(pDV);
      SB_count++;
    }
  }
  // add reservoir outflow DVs
  int res_count=0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){
        name="Q"+to_string(pSB->GetID());
        pDV=new decision_var(name,p,DV_QOUTRES,res_count);
        AddDecisionVar(pDV);
        res_count++;
      }
    }
  }
  // add reservoir stage DVs
  res_count=0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){
        name="h"+to_string(pModel->GetSubBasin(p)->GetID());
        pDV=new decision_var(name,p,DV_STAGE,res_count);
        AddDecisionVar(pDV);
        res_count++;
      }
    }
  }
  // add reservoir delta stage DVs
  res_count=0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){
        name="dh+"+to_string(pModel->GetSubBasin(p)->GetID());
        pDV=new decision_var(name,p,DV_DSTAGE,res_count);
        AddDecisionVar(pDV);
        res_count++;
      }
    }
  }
  res_count = 0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){
        name="dh-"+to_string(pModel->GetSubBasin(p)->GetID());
        pDV=new decision_var(name,p,DV_DSTAGE2,res_count);
        AddDecisionVar(pDV);
        res_count++;
      }
    }
  }
  //add reservoir outlet slack variable
  res_count = 0;
  for (int pp=0;pp<pModel->GetNumSubBasins();pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->GetReservoir()!=NULL){
        name="rs"+to_string(pModel->GetSubBasin(p)->GetID());
        pDV=new decision_var(name,p,DV_RSLACK,res_count);
        AddDecisionVar(pDV);
        res_count++;
      }
    }
  }

  int nSB=pModel->GetNumSubBasins();
  _aDisableSDCurve= new bool [nSB];
  _aRevertToSDCurve =new bool [nSB];
  for (int p = 0; p < nSB; p++) {
    _aDisableSDCurve[p]=false;
    _aRevertToSDCurve[p]=false;
  }

}

//////////////////////////////////////////////////////////////////
/// \brief populates _aUpstreamDemands and _aUpCount arrays
/// called by CDemandOptimizer::InitializeDemands()
//
void  CDemandOptimizer::IdentifyUpstreamDemands()
{
  long long SBID;
  int nSB=_pModel->GetNumSubBasins();
  _aUpCount        =new int  [nSB];
  _aUpstreamDemands=new int *[nSB];
  for (int p=0;p<nSB;p++){
    _aUpstreamDemands[p]=NULL;
    _aUpCount        [p]=0;
  }

  for (int d = 0; d < _nDemands; d++)
  {
    if (!_pDemands[d]->IsUnrestricted())
    {
      SBID=_pDemands[d]->GetSubBasinID();
      while (SBID >= 0) {
        int p=_pModel->GetSubBasinByID(SBID)->GetGlobalIndex();

        if (_pModel->GetSubBasin(p)->IsEnabled()){
          pushIntoIntArray(_aUpstreamDemands[p],d,_aUpCount[p]);
          SBID=_pModel->GetSubBasin(p)->GetDownstreamID();
        }
        else {
          SBID=DOESNT_EXIST;
        }
      }
    }
  }

  /*cout << " ** ** ** ** ** ** ** ** ** ** ** " << endl;
  cout<<"UPSTREAM DEMANDS: "<<endl;
  for (int p = 0; p < _pModel->GetNumSubBasins(); p++)
  {
    if (_pModel->GetSubBasin(p)->IsEnabled()){
      cout <<"   basin "<<p<<" SBID= "<<_pModel->GetSubBasin(p)->GetID()<<"): ";
      for (int i = 0; i < _aUpCount[p]; i++) {
        cout<<_aUpstreamDemands[p][i]<<" ";
      }
      cout<<endl;
    }
  }
  cout<<" ** ** ** ** ** ** ** ** ** ** ** "<<endl;*/
}
//////////////////////////////////////////////////////////////////
/// \brief Initializes Demand decision variables
/// Called once at end of RVM read PRIOR to InitializePostRVM()
/// \params pModel [in] - pointer to model
/// \params Options  [in] - model options structure
//
void CDemandOptimizer::InitializeDemands(CModel* pModel, const optStruct& Options)
{
  if ((Options.noisy) || (_do_debug_level>0)){cout<<"Demand initialization..."<<endl;}

  // reserve memory for delivery arrays
  //------------------------------------------------------------------
  _aDelivery        = new double[_nDemands];
  _aCumDelivery     = new double[_nDemands];
  for (int d=0;d<_nDemands;d++)
  {
    _aDelivery       [d]=0.0;
    _aCumDelivery    [d]=0.0;
  }

  // determine upstream demand connectivity
  //------------------------------------------------------------------
  IdentifyUpstreamDemands();

  int p;
  decision_var *pDV;

  // add delivered demand decision vars
  //------------------------------------------------------------------
  for (int d = 0; d < _nDemands; d++)
  {
    p=pModel->GetSubBasinByID(_pDemands[d]->GetSubBasinID())->GetGlobalIndex();
    pDV=new decision_var(_pDemands[d]->GetName(), p, DV_DELIVERY, d);
    pDV->dem_index=_pDemands[d]->GetLocalIndex(); //ii
    _pDemands[d]->SetGlobalIndex(d);

    AddDecisionVar(pDV);
  }

  // add return flow  decision vars
  //------------------------------------------------------------------
  int r=0;
  for (int d = 0; d < _nDemands; d++)
  {
    if (_pDemands[d]->HasReturnFlow())
    {
      p=DOESNT_EXIST;
      if (_pDemands[d]->GetTargetSBID() != DOESNT_EXIST) {
        p=pModel->GetSubBasinByID(_pDemands[d]->GetTargetSBID())->GetGlobalIndex();
      }

      //pDV=new decision_var(_pDemands[d]->GetName()+"[return]", p, DV_RETURN, r);
      pDV=new decision_var(_pDemands[d]->GetName()+"[return]", p, DV_RETURN, d); //loc_index is d so that demand can be accessed (not r)
      pDV->dem_index=_pDemands[d]->GetLocalIndex(); //ii

      AddDecisionVar(pDV);
      r++;
    }
  }
  _nReturns=r;
}
string ComparisonToString(comparison C)
{
  if (C==COMPARE_IS_EQUAL   ){return "="; }
  if (C==COMPARE_GREATERTHAN){return ">"; }
  if (C==COMPARE_LESSTHAN   ){return "<"; }
  if (C==COMPARE_BETWEEN    ){return "in_range"; }
  if (C==COMPARE_NOT_EQUAL  ){return "!="; }
  return "?";
}
//////////////////////////////////////////////////////////////////
/// \brief Initializes Demand optimization instance
/// \notes to be called after .rvm file read
/// \params pModel [in] - pointer to model
/// \params Options  [in] - model options structure
/// note: Slack variable indices MUST be ordered in same order as used in assembly in lp_solve matrix within SolveManagementProblem()
///   1) reservoir outflow goal
///   2) user-specified goals
//
void CDemandOptimizer::InitializePostRVMRead(CModel* pModel, const optStruct& Options)
{
  if ((Options.noisy) || (_do_debug_level>0)){cout<<"Post-rvm-read initialization..."<<endl;}

  // initialize history arrays
  //------------------------------------------------------------------
  if (_nHistoryItems==0){
    _nHistoryItems=static_cast<int>(rvn_floor(1.0/Options.timestep+REAL_SMALL));//default = 1 day
  }
  _aDhist = NULL;
  _aQhist = new double *[_nEnabledSubBasins];
  _ahhist = new double *[_nEnabledSubBasins];
  _aDhist = new double *[_nEnabledSubBasins];
  _aIhist = new double *[_nEnabledSubBasins];
  _aAhist = new double *[_nEnabledSubBasins];
  ExitGracefullyIf(_aAhist==NULL,"CDemandOptimizer::InitializePostRVMRead",OUT_OF_MEMORY);
  for (int pp=0;pp<_nEnabledSubBasins;pp++){
    _aDhist[pp]=NULL;
    _aQhist[pp] = new double[_nHistoryItems];
    _ahhist[pp] = new double[_nHistoryItems];
    _aDhist[pp] = new double[_nHistoryItems];
    _aIhist[pp] = new double[_nHistoryItems];
    _aAhist[pp] = new double[_nHistoryItems];
    ExitGracefullyIf(_aAhist[pp]==NULL,"CDemandOptimizer::InitializePostRVMRead (2)",OUT_OF_MEMORY);
    for (int i = 0; i < _nHistoryItems; i++) {
      _aQhist[pp][i]=0.0;
      _ahhist[pp][i]=0.0;
      _aDhist[pp][i]=0.0;
      _aIhist[pp][i]=0.0;
      _aAhist[pp][i]=0.0;
    }
  }

  //Add User-defined decision vars to _pDecisionVars array
  //------------------------------------------------------------------
  for (int i = 0; i < _nUserDecisionVars; i++) {
    AddDecisionVar(_pUserDecisionVars[i]);
  }

  int p;
  _nSlackVars = 0;
  CSubBasin    *pSB;
  decision_var *pDV;

  // create 1 slack variable each for environmental min flow goal
  //------------------------------------------------------------------
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p=pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      //created for all basins with environmental min flow or non-zero unusable flow pct
      if (pSB->HasEnviroMinFlow()){
        pDV =  new decision_var("E+" + to_string(pModel->GetSubBasin(p)->GetID()), p, DV_SLACK,_nSlackVars);
        AddDecisionVar(pDV);
        _nSlackVars++;
      }
    }
  }

  // Convert reservoir commands to user-specified constraints
  //   allowed here because it doesnt introduce new DVs
  //------------------------------------------------------------------
  AddReservoirConstraints(Options);

  // Calculate penalty units correction for reservoirs
  //------------------------------------------------------------------
  for (int j = 0; j < _nGoals; j++)
  {
    if ((_pGoals[j]->is_goal) &&  (_pGoals[j]->use_stage_units))
    {
      pSB =_pModel->GetSubBasin(_pGoals[j]->reservoir_index);

      if (pSB->GetReservoir()!=NULL)
      {
        int k=pSB->GetReservoir()->GetHRUIndex();
        if (k!=DOESNT_EXIST){
          _pGoals[j]->units_correction=(_pModel->GetHydroUnit(k)->GetArea()*M2_PER_KM2)/SEC_PER_DAY; //[m]/[dt (d)]->[m3/s];
        }
      }
      else {
        ExitGracefully("InitalizePostRVMRead: invalid reservoir index associated with goal",RUNTIME_ERR);
      }
    }
  }

  // set operating regime penalties to default, if not specified
  //------------------------------------------------------------------
  for (int j = 0; j < _nGoals; j++)
  {
    for (int k=0;k<_pGoals[j]->nOperRegimes;k++){
      if (_pGoals[j]->pOperRegimes[k]->penalty_over ==RAV_BLANK_DATA){_pGoals[j]->pOperRegimes[k]->penalty_over =_pGoals[j]->penalty_over; }
      if (_pGoals[j]->pOperRegimes[k]->penalty_under==RAV_BLANK_DATA){_pGoals[j]->pOperRegimes[k]->penalty_under=_pGoals[j]->penalty_under;}
    }
  }

  // Sift through user-specified goals, update _nSlackVars, reserve memory for _aSlackValues
  //------------------------------------------------------------------
  // ISSUE : THIS IS TOTAL POSSIBLE NUMBER OF SLACK VARIABLES; MAY NOT BE IN PLAY DUE TO CONDITIONALS - for disabled constraints, just set penalty to zero>??
  //
  string nm;

  for (int j = 0; j < _nGoals; j++)
  {
    // ASSUMES ALL EXPRESSIONS IN GOAL/CONSTRAINT ARE EITHER == or >/<, NEVER MIXED.
    if (_pGoals[j]->is_goal) {
      if (_pGoals[j]->pOperRegimes[0]->pExpression->compare == COMPARE_IS_EQUAL)
      {
        _pGoals[j]->slack_ind1=_nSlackVars;
        pDV =  new decision_var("SL+" + to_string(j), p, DV_SLACK,_nSlackVars);
        AddDecisionVar(pDV);
        _nSlackVars++;

        _pGoals[j]->slack_ind2=_nSlackVars;
        pDV =  new decision_var("SL-" + to_string(j), p, DV_SLACK,_nSlackVars);
        AddDecisionVar(pDV);
        _nSlackVars++;
      }
      else if (_pGoals[j]->pOperRegimes[0]->pExpression->compare==COMPARE_LESSTHAN)
      {
        _pGoals[j]->slack_ind1=_nSlackVars;
        pDV =  new decision_var("SL-"+ to_string(j), p, DV_SLACK,_nSlackVars);
        AddDecisionVar(pDV);
        _nSlackVars++;
      }
      else
      {
        _pGoals[j]->slack_ind1=_nSlackVars;
        pDV =  new decision_var("SL+"+ to_string(j), p, DV_SLACK,_nSlackVars);
        AddDecisionVar(pDV);
        _nSlackVars++;
      }
    }
    _pGoals[j]->ever_satisfied=false;
  }

  _aSlackValues = new double[_nSlackVars];
  for (int s = 0; s < _nSlackVars; s++) {
    _aSlackValues[s]=0.0;
  }

  // Map non-linear vars to DVs
  // can only be done here once all DVs are added and have indices
  //------------------------------------------------------------------
  for (int i = 0; i < _nNonLinVars; i++) {
    expressionTerm* term=new expressionTerm();
    if (ConvertToExpressionTerm(_pNonLinVars[i]->target, term, 0, "internal", Options)) {
      _pNonLinVars[i]->DV_index=term->DV_ind-1; //using 0 indexing for dv rather than lp 1 indexing
    }
    else {
      string warn="ManagementOptimization:Initialize cannot convert target '"+_pNonLinVars[i]->target+"' of non-linear variable to decision variable";
      ExitGracefully(warn.c_str(), BAD_DATA_WARN);
    }
    delete term;
  }

  // Initialize user specified time series
  //------------------------------------------------------------------
  for (int i = 0; i < _nUserTimeSeries; i++)
  {
    _pUserTimeSeries[i]->Initialize(Options.julian_start_day,
                                    Options.julian_start_year,
                                    Options.duration,
                                    Options.timestep, true, Options.calendar); //is_observation=true allows for blanks in the time series
  }

  // \todo[funct]: Need to evaluate ALL conditional statements in operating regimes so that issues may be flagged PRIOR to simulation

  // Print summary to screen
  //------------------------------------------------------------------
  if (true)
  {
    cout<<" -----------------------------------------------------------------"<<endl;
    cout<<"  MANAGEMENT OPTIMIZATION SUMMARY                                 "<<endl;
    cout<<" -----------------------------------------------------------------"<<endl;
    cout<<" # Enabled subbasins: "<<_nEnabledSubBasins<<" of "<<pModel->GetNumSubBasins()<<endl;
    cout<<" # Enabled reservoirs/lakes: "<<_nReservoirs<<endl;
    cout<<" # Decision Vars:      "<<_nDecisionVars    <<endl;
    cout<<" # User decision vars: "<<_nUserDecisionVars<<endl;
    cout << "    DV " << setw(4) << "#" << ": " << setw(20) << "name" << " " << setw(12) << "type" << " " << setw(4) << "col" << " " << "loc_index"<< endl;
    for (int i = 0; i < _nDecisionVars; i++)
    {
      cout<<"    DV "<<setw(4)<<i<<": "<<setw(60)<<_pDecisionVars[i]->name<<" "<<setw(12)<<DVTypeToString(_pDecisionVars[i]->dvar_type)<<" ";
      cout<<setw(4)<<GetDVColumnInd(_pDecisionVars[i]->dvar_type,_pDecisionVars[i]->loc_index)<<" "<<_pDecisionVars[i]->loc_index<<endl;
    }

    cout<<" # Demands : "<<_nDemands<<endl;
    for (int d=0; d<_nDemands;d++){
      int ndem=_pModel->GetSubBasinByID(_pDemands[d]->GetSubBasinID())->GetNumWaterDemands();
      int ii  =_pDemands[d]->GetLocalIndex();
      cout << "    " <<setw(4)<< d << ": ID="<<setw(6) << _pDemands[d]->GetDemandID() << " (alias: "<<setw(60)<<_pDemands[d]->GetName()<<") in basin "<<setw(3)<< _pDemands[d]->GetSubBasinID() <<" ("<<ii+1<<" of "<< ndem<<")"<<endl;
    }

    string tmpstr,tmpstr2;
    cout<<" # Lookback intervals: "<<_nHistoryItems<<endl;
    cout<<" # Slack Vars: "        <<_nSlackVars<<endl;
    cout<<" # Named constants : "  <<_nUserConstants<<endl;
    cout<<" # Constraints/Goals: " <<_nGoals<<endl;
    for (int i = 0; i < _nGoals; i++) {
      if (_pGoals[i]->is_goal){tmpstr="[GOAL]      "; }
      else                    {tmpstr="[CONSTRAINT]"; }
      cout<<"    "<<i<<" "<<tmpstr<<": "<<_pGoals[i]->name<<endl;
      for (int k=0; k<_pGoals[i]->nOperRegimes; k++)
      {
        comparison ctype=_pGoals[i]->pOperRegimes[k]->pExpression->compare;
        cout<<"      +oper regime: "<<_pGoals[i]->pOperRegimes[k]->reg_name<<endl;
        cout<<"        +expression: "<<_pGoals[i]->pOperRegimes[k]->pExpression->origexp<<endl;
        cout<<"        +comp. type: "<<ComparisonToString(ctype)<<endl;
        if (ctype==COMPARE_IS_EQUAL){
        cout<<"        +penalty:    ("<<_pGoals[i]->pOperRegimes[k]->penalty_under<<","<<_pGoals[i]->pOperRegimes[k]->penalty_over<<")"<<endl;
        }
        else {
        cout<<"        +penalty:    ("<<_pGoals[i]->pOperRegimes[k]->penalty_under<<")"<<endl;
        }
        for (int j = 0; j < _pGoals[i]->pOperRegimes[k]->nConditions; j++) {
          if (_pGoals[i]->pOperRegimes[k]->pConditions[j]->pExp!=NULL){tmpstr2=_pGoals[i]->pOperRegimes[k]->pConditions[j]->pExp->origexp;}
          else                                                              {tmpstr2=_pGoals[i]->pOperRegimes[k]->pConditions[j]->dv_name;}
          cout<<"        + condition: "<<tmpstr2<<endl;
        }
      }
    }
    cout<<" # Workflow variables: " <<_nWorkflowVars<<endl;
    for (int i = 0; i < _nWorkflowVars; i++) {
      cout<<"    "<<i<<" [WORKFLOWVAR]: "<<_pWorkflowVars[i]->name<<endl;
      for (int k=0; k<_pWorkflowVars[i]->nOperRegimes; k++)
      {
        cout<<"      +oper regime: "<<_pWorkflowVars[i]->pOperRegimes[k]->reg_name<<endl;
        cout<<"        +expression: "<<_pWorkflowVars[i]->pOperRegimes[k]->pExpression->origexp<<endl;
        comparison ctype=_pWorkflowVars[i]->pOperRegimes[k]->pExpression->compare;
        cout<<"        +comp. type: "<<ComparisonToString(ctype)<<endl;
        for (int j = 0; j < _pWorkflowVars[i]->pOperRegimes[k]->nConditions; j++) {
          if (_pWorkflowVars[i]->pOperRegimes[k]->pConditions[j]->pExp!=NULL){tmpstr2=_pWorkflowVars[i]->pOperRegimes[k]->pConditions[j]->pExp->origexp;}
          else                                                               {tmpstr2=_pWorkflowVars[i]->pOperRegimes[k]->pConditions[j]->dv_name;}
          cout<<"        + condition: "<<tmpstr2<<endl;
        }
      }
    }
    cout<<" -----------------------------------------------------------------"<<endl;
    cout<<" -----------------------------------------------------------------"<<endl;
  }
  if ((Options.noisy) || (_do_debug_level>0)){cout<<"   ...end Post-rvm-read initialization."<<endl;}
}


//////////////////////////////////////////////////////////////////
// converts string instring to tokenized array s (preallocated) with Len tokens
// used within AddReservoirConstraints to emulate Parser
//
void TokenizeString(string instring, char **s, int &Len)
{
  // Returns first token
    static char str[256];
    strcpy(str,instring.c_str());
    char *token = strtok(str, " ");

    int i=0;
    while (token != NULL)
    {
        s[i]=token;
        printf("%s\n", token);
        token = strtok(NULL, " ");
        //cout <<"TOKENIZE: "<<s[i] << endl;
        i++;
    }
    Len=i;
}
//////////////////////////////////////////////////////////////////
// adds reservoir constraints as 'user-specified' constraints
// these are done as if the corresponding constraints were read in as expressions from the .rvm file
// initialization step: called from InitializePostRVMFileRead()
//
void CDemandOptimizer::AddReservoirConstraints(const optStruct &Options)
{
  int               p;
  CSubBasin        *pSB;
  string            TSname,SBIDs;
  long long         SBID;
  expressionStruct *exp;
  managementGoal   *pGoal=NULL;
  string            expString;
  string            advice;
  int               Len=0;
  char             *s[MAXINPUTITEMS];

  for (int pp=0;pp<_pModel->GetNumSubBasins();pp++)
  {
    p    =_pModel->GetOrderedSubBasinIndex(pp);
    pSB  =_pModel->GetSubBasin(p);
    SBID =pSB->GetID();
    SBIDs=to_string(SBID);

    if (((pSB->IsEnabled()) && (pSB->GetReservoir()!=NULL)))
    {
      int k=pSB->GetReservoir()->GetHRUIndex();
      if (k==DOESNT_EXIST){
        advice="AddReservoirConstraints: The reservoir in subbasin "+SBIDs+" doesnt have an :HRUID - this will negatively impact the units scaling of management optimization penalties.";
        WriteAdvisory(advice.c_str(), Options.noisy);
      }

      //Max Stage constraints
      // h <= h_max
      //------------------------------------------------------------------------
      TSname="_MaxStage_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString=":Expression !h" + SBIDs+ " < @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);
        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->use_stage_units=true;
        pGoal->reservoir_index=p;
        pGoal->penalty_over=6.0;

        AddGoalOrConstraint(pGoal);
        advice="A :ReservoirMaxStage time series for subbasin "+SBIDs+" has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      //Min Stage constraints
      // Q = Q_min (or zero) if h < h_min
      //------------------------------------------------------------------------
      TSname="_MinStage_" + SBIDs;
      string TSname2="_MinStageFlow_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        if (UserTimeSeriesExists(TSname2)) {
          expString=":Expression !Q" + SBIDs+ " = @ts(" + TSname2 + ",0)";
        }
        else {
          expString=":Expression !Q" + SBIDs+ " = 0.0";
        }

        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->use_stage_units=true;
        pGoal->reservoir_index=p;
        pGoal->penalty_over=6.0;
        AddGoalOrConstraint(pGoal);

        exp_condition *pCond = new exp_condition();

        expString = ":Condition !h" + SBIDs + "[-1] < @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        pCond->pExp=ParseExpression((const char**)(s), Len, 0, "internal",Options);
        pGoal->AddOpCondition(pCond);

        if (GetDebugLevel()>=1){
          SummarizeExpression((const char**)(s),Len,pCond->pExp);
        }

        advice="A :ReservoirMinStage time series for subbasin "+SBIDs+" has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      //Min Flow constraints
      // Q >= Q_min
      //------------------------------------------------------------------------
      TSname="_ResQmin_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString=":Expression !Q" + SBIDs+ " > @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->penalty_over=5.0;
        AddGoalOrConstraint(pGoal);

        advice="A :ReservoirMinimumFlow time series for subbasin "+SBIDs+" has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      //Max Flow constraints
      // Q <= Q_max
      //------------------------------------------------------------------------
      TSname="_ResQmax_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString = ":Expression !Q" + SBIDs + " < @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->penalty_over=5.0;
        AddGoalOrConstraint(pGoal);

        advice = "A :ReservoirMaximumFlow time series for subbasin " + SBIDs + " has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      // Override reservoir flow
      // Q == Q_spec
      //------------------------------------------------------------------------
      TSname="_ResFlow_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString=":Expression !Q" + SBIDs+ " = @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->penalty_over=4.0;
        AddGoalOrConstraint(pGoal);

        advice = "An :OverrideReservoirFlow time series for subbasin " + SBIDs + " has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      // Maximum Q delta
      // Q^{n+1} < dQ/dt * dt +Q^{n}
      //------------------------------------------------------------------------
      TSname="_MaxQDelta_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString = ":Expression !Q" + SBIDs + " < @ts(" + TSname + ",0) * 86400 +!Q"+SBIDs+"[-1]"; //TBD - check if this is !Q[0] or !Q[-1]
        //expString = "!q" + SBIDs + " < @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->penalty_over=3.0;
        AddGoalOrConstraint(pGoal);

        advice = "An :ReservoirMaxQDelta time series for subbasin " + SBIDs + " has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      // Max Q Decrease
      // Q^{n+1} > (-dQ/dt) * dt +Q^{n}
      //------------------------------------------------------------------------
      TSname="_MaxQDecrease_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString = ":Expression !Q" + SBIDs + " > @ts(" + TSname + ",0) * -86400 +!Q"+SBIDs+"[-1]"; //TBD - check if this is !Q[0] or !Q[-1]
        //expString = "!q" + SBIDs + " < @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->penalty_over=3.0;
        AddGoalOrConstraint(pGoal);

        advice = "An :ReservoirMaxQDecrease time series for subbasin " + SBIDs + " has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }

      // Target Stage
      // h == h_target
      //------------------------------------------------------------------------
      TSname="_TargetStage_" + SBIDs;
      if (UserTimeSeriesExists(TSname))
      {
        expString=":Expression !h" + SBIDs+ " = @ts(" + TSname + ",0)";
        TokenizeString(expString, s, Len);
        exp = ParseExpression((const char**)(s), Len, 0, "internal",Options);

        pGoal=new managementGoal();
        pGoal->name=TSname;
        pGoal->is_goal=true;
        pGoal->AddExpression(exp);
        pGoal->use_stage_units=true;
        pGoal->reservoir_index=p;
        pGoal->penalty_over=2.0;
        AddGoalOrConstraint(pGoal);

        advice = "An :ReservoirTargetStage time series for subbasin " + SBIDs + " has been added to the management optimization formulation";
        WriteAdvisory(advice,false);
      }
    }
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Updates workflow variables
/// called every time step by SolveManagementProblem() prior to solve
//
void CDemandOptimizer::UpdateWorkflowVariables(const time_struct &tt,const optStruct &Options, int iter)
{
  double t=tt.model_time;
  bool op_is_active;
  int active_regime;
  for (int i = 0; i < _nWorkflowVars; i++) {
    active_regime=DOESNT_EXIST;
    for (int k=0;k<_pWorkflowVars[i]->nOperRegimes;k++)
    {
      op_is_active=CheckOpRegimeConditions(_pWorkflowVars[i]->pOperRegimes[k],tt, Options);
      if (op_is_active){
        active_regime=k;
        break;
      }
    }
    if (active_regime!=DOESNT_EXIST){
      if ((_pWorkflowVars[i]->iterate) || (iter==0)){
        _pWorkflowVars[i]->current_val=EvaluateExpression(_pWorkflowVars[i]->pOperRegimes[active_regime]->pExpression,t,true);
      }
    }
  }
}
//////////////////////////////////////////////////////////////////
/// \brief Updates history arrays
/// called every time step by SolveManagementProblem() prior to solve
//
void CDemandOptimizer::UpdateHistoryArrays()
{
  int p;
  int pp=0;
  for (int ppp=0;ppp<_pModel->GetNumSubBasins();ppp++)
  {
    p=_pModel->GetOrderedSubBasinIndex(ppp);
    CSubBasin *pSB=_pModel->GetSubBasin(p);
    if (pSB->IsEnabled())
    {
      pp=_aSBIndices[p];
      for (int i = _nHistoryItems-1; i>0; i--) {
        _aQhist[pp][i]=_aQhist[pp][i-1];
        _aDhist[pp][i]=_aDhist[pp][i-1];
        _aIhist[pp][i]=_aIhist[pp][i-1];
        _ahhist[pp][i]=_ahhist[pp][i-1];
        _aAhist[pp][i]=_aAhist[pp][i-1];
      }
      _aQhist[pp][0]=pSB->GetOutflowRate();
      _aDhist[pp][0]=0.0;
      _aIhist[pp][0]=0.0;
      _ahhist[pp][0]=0.0;
      _aAhist[pp][0]=0.0;
      for (int ii=0;ii<pSB->GetNumWaterDemands();ii++){
        _aDhist[pp][0]+=pSB->GetDemandDelivery(ii);
      }
      if (pSB->GetReservoir()!=NULL){
        _aIhist[pp][0]=pSB->GetChannelOutflowRate();
        _ahhist[pp][0]=pSB->GetReservoir()->GetResStage();
        _aAhist[pp][0]=pSB->GetReservoir()->GetSurfaceArea();
      }
    }
  }
}
#ifdef _LPSOLVE_
void CDemandOptimizer::IncrementAndSetRowName(lp_lib::lprec *pLinProg,int &rowcount,const string &name)
{
  rowcount++;
  string rowname=name;
  lp_lib::set_row_name(pLinProg, rowcount, &rowname[0]);
}
#endif
//////////////////////////////////////////////////////////////////
// indexing for DV vector
// 0          .. nSB-1 - outflow of stream reach p
// nSB        .. nSB+1*nRes-1 - reservoir outflows
// nSB+nRes   .. nSB+2*nRes-1 - reservoir stages
// nSB+2*nRes .. nSB+3*nRes-1 - reservoir binary variables
// nSB+2*nRes .. nSB+2*nRes+nDem-1 - satisfied demand
// nSB+2*nRes+nDem .. nSB+2*nRes+nDem+nDV - user-specified decision variables
// remaining: slack vars - [#enviro min flow + # user <=/>= goals + 2* # user == goals + all reservoir goals ]
//
int CDemandOptimizer::GetDVColumnInd(const dv_type typ, const int counter) const
{
  int N=5;

  if      (typ==DV_QOUT    ){return counter+1;}
  else if (typ==DV_QOUTRES ){return _nEnabledSubBasins+counter+1;}
  else if (typ==DV_STAGE   ){return _nEnabledSubBasins+_nReservoirs+counter+1;}
  else if (typ==DV_DSTAGE  ){return _nEnabledSubBasins+2*_nReservoirs+counter+1;}
  else if (typ==DV_DSTAGE2 ){return _nEnabledSubBasins+3*_nReservoirs+counter+1;}
  else if (typ==DV_RSLACK  ){return _nEnabledSubBasins+4*_nReservoirs+counter+1;}
  else if (typ==DV_DELIVERY){return _nEnabledSubBasins+N*_nReservoirs+counter+1;}
  else if (typ==DV_RETURN  ){return _nEnabledSubBasins+N*_nReservoirs+_nDemands+counter+1;}
  else if (typ==DV_USER    ){return _nEnabledSubBasins+N*_nReservoirs+_nDemands+_nReturns+counter+1; }
  else if (typ==DV_SLACK   ){return _nEnabledSubBasins+N*_nReservoirs+_nDemands+_nReturns+_nUserDecisionVars+counter+1;}

  return 0;
}
//////////////////////////////////////////////////////////////////
/// \brief prepares demand optimization problem
/// \notes to be called every time step prior to demand updates and routing mass balance from Solvers.cpp
/// \params pModel [in] - pointer to model
/// \params Options  [in] - model options structure
/// \params tt [in] - model time structure
//
void CDemandOptimizer::PrepDemandProblem(CModel *pModel, const optStruct &Options, const time_struct &tt)
{
  // update history arrays from previous timestep
  // ----------------------------------------------------------------
  UpdateHistoryArrays();

  // evaluates value of all workflow variables for this time step
  // ----------------------------------------------------------------
  UpdateWorkflowVariables(tt,Options,0);
}
//////////////////////////////////////////////////////////////////
/// \brief Solves demand optimization problem
/// \notes to be called every time step in lieu of routing mass balance
/// \params pModel [in] - pointer to model
/// \params Options  [in] - model options structure
/// \params aSBrunoff [in] - array of current amount of runoff released to each subbasin (m3)  [size:nSubBasins]
/// \params tt [in] - model time structure
//
void CDemandOptimizer::SolveManagementProblem(CModel *pModel, const optStruct &Options, const double *aSBrunoff,const time_struct &tt)
{
#ifdef _LPSOLVE_

  int    d,i,p,s;
  double RHS;
  int    retval;
  double demand_penalty_sum=0; //sum (P * Dstar) to be added to global obj function such that min is zero
  double tstep=Options.timestep;
  string rowname;
  int    rowcount=0;

  CSubBasin *pSB;

  /*ofstream RDEBUG;
  string tmpFilename=FilenamePrepare("RSLACK_debug.csv",Options);

  if (tt.model_time == 0) {
    RDEBUG.open(tmpFilename.c_str());
    RDEBUG<<"time,iter,";
    for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
    {
      p   =pModel->GetOrderedSubBasinIndex(pp);
      pSB =pModel->GetSubBasin(p);
      long long SBID=pSB->GetID();
      if ((pSB->IsEnabled()) && (pSB->GetReservoir() != NULL))
      {
        RDEBUG<<"hg_"<<SBID<<",Qg_"<<SBID<<",dQdh_"<<SBID<<",hsol_"<<SBID<<",Qsol_"<<SBID<<",Rsol_"<<SBID<<",";
      }
    }
    RDEBUG<<endl;
  }
  else{
    RDEBUG.open(tmpFilename.c_str(),ios::app);
  }*/

  double t=tt.model_time;
  int nn=static_cast<int>((t+TIME_CORRECTION)/Options.timestep);//end-of timestep index

  int    *col_ind=new int    [_nDecisionVars]; //index of column to insert value in current row (1:nDV, not zero-indexed)
  double *row_val=new double [_nDecisionVars]; //values of row[col_ind]
  double *dDV    =new double [_nDecisionVars]; //change in decision variables between iterations
  double *h_iter =new double [_pModel->GetNumSubBasins()]; //value of stage from previous iteration for all reservoirs
  double *Q_iter =new double [_pModel->GetNumSubBasins()]; //value of reservoir outflows from previous iteration for all reservoirs
  int    *lprow  =new int    [_pModel->GetNumSubBasins()]; //index of goal equation for non-linear reservoir stage discharge curve in subbasin p
  int    *lpsbrow=new int    [_pModel->GetNumSubBasins()]; //index of constraint equation for subbasin reaches
  int  *lplakerow=new int    [_pModel->GetNumSubBasins()]; //index of lake mass balance equation
  int  *lpgoalrow=new int    [_nGoals];                    //index of goal equation for all user-specified goals

  double **aQiterHist=NULL,**ahiterHist=NULL;
  int    **aBinHist=NULL;
  bool   *aInfeasHist= new bool [_maxIterations];

  aQiterHist=new double *[_pModel->GetNumSubBasins()];
  ahiterHist=new double *[_pModel->GetNumSubBasins()];
  aBinHist  =new int *[_pModel->GetNumSubBasins()];
  ExitGracefullyIf(ahiterHist==NULL,"CDemandOptimizer::InitializePostRVMRead",OUT_OF_MEMORY);
  for (int p=0;p<_pModel->GetNumSubBasins();p++){
    ahiterHist[p]=NULL;
    aQiterHist[p] = new double[_maxIterations];
    ahiterHist[p] = new double[_maxIterations];
    aBinHist  [p] = new int   [_maxIterations];
    ExitGracefullyIf(ahiterHist[p]==NULL,"CDemandOptimizer::InitializePostRVMRead (2)",OUT_OF_MEMORY);
    for (int i = 0; i < _maxIterations; i++) {
      aQiterHist[p][i]=0.0;
      ahiterHist[p][i]=0.0;
      aBinHist  [p][i]=0;
    }
  }
  for (int i = 0; i < _maxIterations; i++) {
    aInfeasHist[i]=false;
  }
  // instantiate linear programming solver
  // ----------------------------------------------------------------
  lp_lib::lprec *pLinProg;

  pLinProg=lp_lib::make_lp(0,_nDecisionVars);
  if (pLinProg==NULL){ExitGracefully("Error in SolveManagementProblem(): couldn construct new linear programming model",RUNTIME_ERR);}

  char name[200];
  strcpy(name,"RavenLPSolve");
  lp_lib::set_lp_name(pLinProg,name);

  for (int i=0;i<_nDecisionVars;i++)
  {
    strcpy(name,_pDecisionVars[i]->name.c_str());
    lp_lib::set_col_name(pLinProg, i + 1, name);
  }

  // Set upper bounds of delivery (D) to demand (D*) (preferred to adding constraint)
  // ----------------------------------------------------------------
  for (int d = 0; d < _nDemands; d++)
  {
    retval=lp_lib::set_upbo(pLinProg,GetDVColumnInd(DV_DELIVERY,d), _pDemands[d]->GetDemand());
    ExitGracefullyIf(retval!=1,"SolveManagementProblem::Error adding demand upper bound",RUNTIME_ERR);
  }

  // Set upper bounds of return (R) to max return (R*) (preferred to adding constraint)
  // ----------------------------------------------------------------
  int r=0;
  for (int d = 0; d < _nDemands; d++)
  {
    if (_pDemands[d]->HasReturnFlow()){
      retval=lp_lib::set_upbo(pLinProg,GetDVColumnInd(DV_RETURN,r), _pDemands[d]->GetReturnFlowTarget());
      ExitGracefullyIf(retval!=1,"SolveManagementProblem::Error adding demand upper bound",RUNTIME_ERR);
      r++;
    }
  }

  // Set lower bounds of stages to min stage -2m
  // ----------------------------------------------------------------
  int res_count=0;
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p  =pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled() && (pSB->GetReservoir()!=NULL))
    {
       double minstage=pSB->GetReservoir()->GetDryStage(); // \todo[funct] - properly handle drying out of reservoir
       retval=lp_lib::set_lowbo(pLinProg,GetDVColumnInd(DV_STAGE,res_count), minstage-20);
       ExitGracefullyIf(retval!=1,"SolveManagementProblem::Error adding stage lower bound",RUNTIME_ERR);
       res_count++;
    }
  }

  // Set bounds of user-specified decision variables
  // ----------------------------------------------------------------
  int userct=0;
  for (int i = 0; i < _nDecisionVars; i++) {
    if (_pDecisionVars[i]->dvar_type==DV_USER){
      if (_pDecisionVars[i]->max < ALMOST_INF * 0.99) {
        retval=lp_lib::set_upbo(pLinProg,GetDVColumnInd(DV_USER,userct), _pDecisionVars[i]->max);
        ExitGracefullyIf(retval!=1,"SolveManagementProblem::Error adding decision variable upper bound",RUNTIME_ERR);
      }
      if (_pDecisionVars[i]->min != 0.0) {
        retval=lp_lib::set_lowbo(pLinProg,GetDVColumnInd(DV_USER,userct), _pDecisionVars[i]->min);
        ExitGracefullyIf(retval!=1,"SolveManagementProblem::Error adding decision variable lower bound",RUNTIME_ERR);
      }
      userct++;
    }
  }

  // Prepare flow diversion estimates
  // ----------------------------------------------------------------
  int     pDivert;
  double  div_Q=0;
  double  sum_diverted=0;
  double *aDivert  =new double [pModel->GetNumSubBasins()]; //< diversion TO basin p (from prev timestep)
  double *aDivGuess=new double [pModel->GetNumSubBasins()]; //< diversion FROM basin p (non-linear)
  for (int p = 0; p<pModel->GetNumSubBasins(); p++)
  {
    aDivert  [p]=0;
    aDivGuess[p]=0;
  }
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p  =pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    sum_diverted=0;
    for(int i=0;i<pSB->GetNumDiversions();i++)
    {
      div_Q=pSB->GetDiversionFlow(i,pSB->GetLastOutflowRate(),Options,tt,pDivert);//[m3/s]
      if(pDivert!=DOESNT_EXIST)
      {
        aDivert[pDivert]+=div_Q;
      }
      sum_diverted+=div_Q;
    }
    aDivGuess[p]=sum_diverted; // a guess because GetDiversionFlow may be non-linear
  }

  lp_lib::set_add_rowmode(pLinProg, TRUE); //readies lp_lib to add rows and objective function

  // ----------------------------------------------------------------
  // create objective function : minimize(sum(penalty*undelivered demand) + sum(penalty*violations (slack vars)))
  // ----------------------------------------------------------------
  i=0;

  //add blank penalty to objective function for models without any goals/demand -> 0*Q_0-->min
  // ----------------------------------------------------------------
  col_ind[i]=GetDVColumnInd(DV_QOUT,0);
  row_val[i]=0.0;
  i++;

  // penalties for unmet demand
  // ----------------------------------------------------------------
  for (int d = 0; d < _nDemands; d++)
  {
    demand_penalty_sum+=(_pDemands[d]->GetPenalty()*_pDemands[d]->GetDemand());

    col_ind[i]=GetDVColumnInd(DV_DELIVERY,d);
    row_val[i]=-_pDemands[d]->GetPenalty(); //this maximizes delivery
    i++;
  }

  // penalties for unsatisfied return flows (maximize)
  // ----------------------------------------------------------------
  r=0;
  double frac;
  for (int d = 0; d < _nDemands; d++) {
    if (_pDemands[d]->HasReturnFlow())
    {
      col_ind[i]=GetDVColumnInd(DV_RETURN,r);
      row_val[i]=-_pDemands[d]->GetPenalty()*0.95;
      i++;
      r++;
    }
  }

  // enviro min flow goal penalties (_nEnviroFlowGoals slack vars)
  // ----------------------------------------------------------------
  int firstEnvFlowSlackIndex=0;
  _nEnviroFlowGoals=0;
  s=0;
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p  =pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    if (pSB->IsEnabled()){
      if (pSB->HasEnviroMinFlow())  {
        col_ind[i]=GetDVColumnInd(DV_SLACK,s);
        row_val[i]=1.0;
        i++; s++;
        _nEnviroFlowGoals++;
      }
    }
  }
  // dstage penalties (minimized dh+ + dh- so only one is positive)
  // ----------------------------------------------------------------
  res_count=0;
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p   =pModel->GetOrderedSubBasinIndex(pp);
    pSB =pModel->GetSubBasin(p);
    if ((pSB->IsEnabled()) && (pSB->GetReservoir() != NULL))
    {
      col_ind[i] = GetDVColumnInd(DV_DSTAGE, res_count);
      row_val[i]=1.0;
      i++;
      col_ind[i] = GetDVColumnInd(DV_DSTAGE2, res_count);
      row_val[i]=1.0;
      i++;
      res_count++;
    }
  }
  // RSLACK penalties (want to be zero)
  // ----------------------------------------------------------------
  res_count=0;
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p   =pModel->GetOrderedSubBasinIndex(pp);
    pSB =pModel->GetSubBasin(p);
    if ((pSB->IsEnabled()) && (pSB->GetReservoir() != NULL))
    {
      col_ind[i] = GetDVColumnInd(DV_RSLACK, res_count);
      row_val[i]=PENALTY_MAXIMUM; //maximum possible penalty
      i++;
      res_count++;
    }
  }
  // user-specified goal penalties
  // ----------------------------------------------------------------
  bool op_is_active;
  double penalty_over,penalty_under;
  int firstUserSlackIndex=s;
  for (int j = 0; j < _nGoals; j++)
  {
    _pGoals[j]->conditions_satisfied=false;
    _pGoals[j]->active_regime=DOESNT_EXIST;

    // ASSUMES ALL OP REGIME EXPRESSIONS IN GOAL/CONSTRAINT ARE EITHER == or >/<, NEVER MIXED.
    // TODO - really need to also determine wheter constraint is even valid (e.g., due to BLANK_DATA in @ts). right now this is withheld until AddConstraintToLP called
    for (int k=0;k<_pGoals[j]->nOperRegimes;k++)
    {
      op_is_active=CheckOpRegimeConditions(_pGoals[j]->pOperRegimes[k],tt, Options);
      if (op_is_active){
        _pGoals[j]->conditions_satisfied=true;
        _pGoals[j]->active_regime=k;
        _pGoals[j]->ever_satisfied=true;

        if (_pGoals[j]->is_goal)
        {
          penalty_over =_pGoals[j]->pOperRegimes[k]->penalty_over;
          penalty_under=_pGoals[j]->pOperRegimes[k]->penalty_under;

          penalty_under*=_pGoals[j]->units_correction;
          penalty_over *=_pGoals[j]->units_correction;

          col_ind[i]=GetDVColumnInd(DV_SLACK,s);
          row_val[i]=penalty_over;
          i++;
          if (_pGoals[j]->pOperRegimes[k]->pExpression->compare == COMPARE_IS_EQUAL) //two slack variables
          {
            col_ind[i]=GetDVColumnInd(DV_SLACK,s+1);
            row_val[i]=penalty_under;
            i++;
          }
        }

        k=_pGoals[j]->nOperRegimes+1; //successfully found operating regime - stop searching through remaining operating regimes
      }
    }

    //ensure slack counters are properly incremented (only goals have slack vars)
    if (_pGoals[j]->is_goal)
    {
      s++;
      if (_pGoals[j]->pOperRegimes[0]->pExpression->compare == COMPARE_IS_EQUAL) //two slack variables
      {
        s++;
      }
    }
  }

  retval = lp_lib::set_obj_fnex(pLinProg,i, row_val, col_ind);
  ExitGracefullyIf(retval==0,"SolveManagementProblem: Error specifying objective function",RUNTIME_ERR);

  lp_lib::set_row_name(pLinProg, rowcount, "Objective F");

  IncrementAndSetRowName(pLinProg,rowcount,"BlankGoal");

  // ----------------------------------------------------------------
  // add mass balance constraints
  // ----------------------------------------------------------------

  // river routing mass balance constraints (WORKING)
  // ----------------------------------------------------------------
  double  U_0,U_n;
  int     nInlets;
  long long SBID;
  int     p_in[10]; //assumes<10 inlets
  int     p2,id;
  dv_type dvtype;
  bool    assimilating;
  double  Qobs,Qobs2;

  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p  =pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);
    //------------------------------------------------------------------------
    // Mass balance equation at reach outlet:
    // Q_p = (Qin +Qin2 )*U0 + sum(Ui*Qn-i) + Runoff - Div_out(Q) + Div_in - Delivered + Qadded + U_0*Qadded2 +Qreturn
    // Q_p-U_0*Qin-U_0*Qin2... +Delivered -Qreturn= sum(Ui*Qn-i) + Runoff - Div_out(Q) + Div_in + Qadded + U_0*Qadded2
    //
    // or, if assimilating flows, use direct insertion:
    // Q_p = Q*_p
    //------------------------------------------------------------------------
    if (pSB->IsEnabled())
    {
      U_0 =pSB->GetRoutingHydrograph()[0];
      SBID=pSB->GetID();

      i=0;
      Qobs =_pModel->GetObservedFlow(p,nn  );
      Qobs2=_pModel->GetObservedFlow(p,nn+1);
      assimilating = ((Options.assimilate_flow) && (pSB->UseInFlowAssimilation()) && (Qobs!=RAV_BLANK_DATA) && (pSB->GetReservoir()==NULL));

      // outflow term  =============================
      col_ind[i]=GetDVColumnInd(DV_QOUT,_aSBIndices[p]);
      row_val[i]=1.0;
      i++;

      if (!assimilating)
      {
        // inflow terms  =============================
        nInlets=0;
        for (int ppp=0;ppp<pModel->GetNumSubBasins();ppp++) //todo[optimize] - pre-process this or otherwise speedup _aSBInlets[p][ppp], _aSBInletCount[p]
        {
          p2=pModel->GetOrderedSubBasinIndex(ppp);
          if (pModel->GetSubBasin(p2)->GetDownstreamID() == SBID) {
            p_in[nInlets]=p2;
            nInlets++;
          }
        }
        for (int in = 0; in < nInlets; in++)
        {
          dvtype=DV_QOUT;      id=_aSBIndices[p_in[in]];
          if (pModel->GetSubBasin(p_in[in])->GetReservoir() != NULL) {
            dvtype=DV_QOUTRES; id=_aResIndices[p_in[in]];
          }
          col_ind[i]=GetDVColumnInd(dvtype,id);
          row_val[i]=-U_0;
          i++;
        }
        // \todo - have to remove any water from upstream control structures with different target basin
        // this is because DV_QOUTRES represents all outflow from the reservoir, not just that going to pdown  
        // this flow likely has to be given its own DV 
        /*for(int in = 0; in < nInlets; in++)
        {
          if (pModel->GetSubBasin(p_in[in])->GetReservoir() != NULL) {
            CReservoir *pRes=pModel->GetSubBasin(p_in[in])->GetReservoir();
            for (int i=0;i<pRes->GetNumControlStructures();i++){
              if (pRes->GetControlFlowTarget(i)!=SBID){
                dvtype=DV_QOUTCTRL; id=iCtrlDiv;
                col_ind[i]=GetDVColumnInd(dvtype,id);
                row_val[i]=+U_0;
                i++;
                iCtrlDiv++;
              }
            }
          }
        }*/
        // demand terms  =================================
        for (int ii = 0; ii<pSB->GetNumWaterDemands();ii++)
        {
          d=pSB->GetWaterDemandObj(ii)->GetGlobalIndex();
          col_ind[i]=GetDVColumnInd(DV_DELIVERY,d);
          row_val[i]=1.0;
          i++;
        }

        // return flow terms =============================
        int r=0;
        for (int d = 0; d < _nDemands; d++)
        {
          if (_pDemands[d]->HasReturnFlow()){
		        if ((_pDemands[d]->GetTargetSBID()==SBID)) {
              col_ind[i]=GetDVColumnInd(DV_RETURN,r);
              row_val[i]=-1.0;
              i++;
		        }
		        r++;
          }
        }

        RHS=0;
        RHS+=pSB->GetSpecifiedInflow (t)*U_0;
        RHS+=pSB->GetDownstreamInflow(t);
        RHS-=aDivGuess[p]; //diverted from (guess based upon last Q)
        RHS+=aDivert  [p]; //diverted to   (delayed by one day, based upon yesterday's Q)
        for (int n = 1; n < pSB->GetInflowHistorySize(); n++) {
          U_n=pSB->GetRoutingHydrograph()[n];
          RHS+=U_n*pSB->GetInflowHistory()[n-1]; // [n-1] is because this inflow history has not yet been updated (no corrections required here to handle upstream reservoir control structure)
          RHS+=U_n*pSB->GetSpecifiedInflow(t-n*Options.timestep);
        }
        for (int n = 1; n < pSB->GetLatHistorySize(); n++) {
          RHS += pSB->GetUnitHydrograph()[n] * max(pSB->GetLatHistory()[n-1],0.0);   // [n-1] is because this inflow history has not yet been updated
        }
        RHS+=max(aSBrunoff[p],0.0)/(tstep*SEC_PER_DAY)*pSB->GetUnitHydrograph()[0];  // [m3]->[m3/s]
      }
      else //assimilating - skip mass balance
      {
        if (Qobs2 != RAV_BLANK_DATA) {RHS=0.5*(Qobs+Qobs2);}
        else                         {RHS=Qobs;            }
      }

      retval = lp_lib::add_constraintex(pLinProg,i,row_val,col_ind,ROWTYPE_EQ,RHS);
      ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding mass balance constraint",RUNTIME_ERR);
      IncrementAndSetRowName(pLinProg,rowcount,"reach_MB_"+to_string(pSB->GetID()));

      lpsbrow[p]=lp_lib::get_Nrows(pLinProg);
    }
  }

  //AddLakeMBEquations     (pLinProg,lplakeindex);
  //AddLakeOutflowEquations(pLinProg,lpindex);

  // Lake mass balance constraints (WORKING - EVEN NON-LINEAR!)
  //----------------------------------------------------------------
  CReservoir *pRes;
  int         k;
  double      Adt,ET,precip,seepage(0);
  double      h_old,dQdh,Qout_last,Qin_last,h_obs,h_dry;
  bool        assim_stage(false);

  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p   =pModel->GetOrderedSubBasinIndex(pp);
    pSB =pModel->GetSubBasin(p);
    pRes=pSB->GetReservoir();

    if ((pSB->IsEnabled()) && (pRes != NULL))
    {
      Qobs=_pModel->GetObservedFlow(p,nn);
      assimilating = ((Options.assimilate_flow) && (pSB->UseInFlowAssimilation()) && (Qobs!=RAV_BLANK_DATA));

      h_obs = pRes->GetObsStage(nn);
      assim_stage = ((Options.assimilate_stage) &&  (pRes->UseInStageAssimilation()) && (h_obs!=RAV_BLANK_DATA));

      h_old = pRes->GetResStage();
      h_dry = pRes->GetDryStage();
      upperswap(h_old,h_dry+0.001); //otherwise, instantaneous violation of system of equations

      // Lake mass balance equation (or stage assimilation)
      //----------------------------------------------------------------
      if (!assim_stage)
      {
        // First constraint equation (mass balance):
        // -----------------------------------------------------------------------
        // dV/dh*(hnew-hold)/dt=(Qin-Qout-ET*A+P*A-sum demands-seep)
        //  A/dt * (dh^+-dh^-) - 0.5 * Qin^{n+1} + 0.5 * Qout^{n+1} + 1.0*{demands} = P*A-ET*A-seep+0.5*Qin^n-0.5*Qout^n  
        //  h-dh=hold
        //  must fix area at A^n-1 and stage used for flows at h^n-1
        //------------------------------------------------------------------------

        Qin_last =pSB->GetReservoirInflow();
        Qout_last=pRes->GetOutflowRate();

        Adt      =pRes->GetSurfaceArea()/Options.timestep/SEC_PER_DAY;
        k        =pRes->GetHRUIndex();
        ET=0.0;
        if (pRes->GetHRUIndex() != DOESNT_EXIST) {
          ET   =pModel->GetHydroUnit(k)->GetForcingFunctions()->OW_PET / SEC_PER_DAY / MM_PER_METER; //average for timestep, in m/s
          ET  *=pModel->GetHydroUnit(k)->GetSurfaceProps()->lake_PET_corr;
          ET  *=pRes->GetSurfaceArea(); //m3/s
        }

        precip=pRes->GetReservoirPrecipGains(Options.timestep)/Options.timestep/SEC_PER_DAY; //[m3]->[m3/s] (confirmed: this is properly updated before MO call)
        /*if (_seepage_const>0) {seepage=_seepage_const*(_stage-_local_GW_head); //[m3/s]}*/

        i=0;
        col_ind[i]=GetDVColumnInd(DV_QOUT   ,_aSBIndices[p]);//Qin
        row_val[i]=-0.5;
        i++;

        col_ind[i]=GetDVColumnInd(DV_QOUTRES,_aResIndices[p]);//Qout
        row_val[i]=+0.5;
        i++;

        col_ind[i]=GetDVColumnInd(DV_DSTAGE  ,_aResIndices[p]);//dh^+
        row_val[i]=Adt;
        i++;

        col_ind[i]=GetDVColumnInd(DV_DSTAGE2 ,_aResIndices[p]);//dh^-
        row_val[i]=-Adt;
        i++;

        for (int ii = 0; ii<pSB->GetReservoir()->GetNumWaterDemands();ii++)
        {
            d=pRes->GetWaterDemandObj(ii)->GetGlobalIndex();
            col_ind[i]=GetDVColumnInd(DV_DELIVERY  ,d);
            row_val[i]=+1.0;
            i++;
        }

        RHS=(precip-ET)-seepage-0.5*Qout_last+0.5*Qin_last;

        retval = lp_lib::add_constraintex(pLinProg,i,row_val,col_ind,ROWTYPE_EQ,RHS);
        ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding reservoir mass balance constraint",RUNTIME_ERR);
        IncrementAndSetRowName(pLinProg,rowcount,"reser_MB_"+to_string(pSB->GetID()));

        lplakerow[p]=lp_lib::get_Nrows(pLinProg);
      }
      else  //(assim_stage==true)
      {
        // lake assimilation equation - solves for dh
        // dh+-dh- = h_obs-h_old

        col_ind[0]=GetDVColumnInd(DV_DSTAGE  ,_aResIndices[p]);  row_val[0]=1.0;
        col_ind[1]=GetDVColumnInd(DV_DSTAGE2 ,_aResIndices[p]);  row_val[1]=-1.0;
        RHS=h_obs-h_old;

        retval = lp_lib::add_constraintex(pLinProg,2,row_val,col_ind,ROWTYPE_EQ,RHS);
        ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding stage assimilation constraint",RUNTIME_ERR);
        IncrementAndSetRowName(pLinProg,rowcount,"reser_MB_"+to_string(pSB->GetID()));
      }

      // Equation: Definition of delta h
      //-------------------------------------------------------
      col_ind[0]=GetDVColumnInd(DV_STAGE,  _aResIndices[p]);  row_val[0]= 1.0;
      col_ind[1]=GetDVColumnInd(DV_DSTAGE, _aResIndices[p]);  row_val[1]=-1.0;
      col_ind[2]=GetDVColumnInd(DV_DSTAGE2,_aResIndices[p]);  row_val[2]=+1.0;
      RHS=h_old;//-h_dry;

      retval = lp_lib::add_constraintex(pLinProg,3,row_val,col_ind,ROWTYPE_EQ,RHS);
      ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding delta stage definition",RUNTIME_ERR);
      IncrementAndSetRowName(pLinProg,rowcount,"dh_def_"+to_string(pSB->GetID()));

      // Second goal equation (relation between Qout and h):
      //-------------------------------------------------------
      // may be overridden by other management expressions with larger penalties
      if ((!assimilating) && ((!_aDisableSDCurve[p]) || (_aRevertToSDCurve[p])))
      {
        // linearized storage -discharge curve
        //   Qout = Qout_guess + dQ/dh * (h-h_guess) if h> h_sill
        //   Qout = 0                                if h<=h_sill
        // handled via 5 constraint equations

        double h_guess=h_old; //first guess - h unchanged
        double Q_guess;

        Q_guess=pRes->GetDischargeFromStage(h_guess,nn);
        dQdh   =pRes->GetStageDischargeDerivative(h_guess,nn);
        h_iter[p]=h_guess;
        upperswap(dQdh,0.0001);
        col_ind[0]=GetDVColumnInd(DV_QOUTRES ,_aResIndices[p]); row_val[0]=1.0;
        col_ind[1]=GetDVColumnInd(DV_DSTAGE  ,_aResIndices[p]); row_val[1]=-dQdh;
        col_ind[2]=GetDVColumnInd(DV_DSTAGE2 ,_aResIndices[p]); row_val[2]=+dQdh;
        col_ind[3]=GetDVColumnInd(DV_RSLACK  ,_aResIndices[p]); row_val[3]=-1.0;

        RHS       =Q_guess-dQdh*(h_guess-h_old);

        retval = lp_lib::add_constraintex(pLinProg,4,row_val,col_ind,ROWTYPE_EQ,RHS);
        ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding stage discharge constraint F",RUNTIME_ERR);
        IncrementAndSetRowName(pLinProg,rowcount,"reserv_Q"+to_string(pSB->GetID()));

        lprow[p]=lp_lib::get_Nrows(pLinProg);
      }
      else if (assimilating)
      {
        //------------------------------------------------------------------------
        // Assimilating
        //  Q^n+1 == Qobs
        //------------------------------------------------------------------------

        col_ind[0]=GetDVColumnInd(DV_QOUTRES,_aResIndices[p]); row_val[0]=1.0;
        RHS=Qobs;

        retval = lp_lib::add_constraintex(pLinProg,1,row_val,col_ind,ROWTYPE_EQ,RHS);
        IncrementAndSetRowName(pLinProg,rowcount,"reserv_Q_F"+to_string(pSB->GetID()));

        lprow[p]=lp_lib::get_Nrows(pLinProg);

        h_iter[p]=-1;
      }
      else /* if (aDisableSDCurve[p])*/ 
      {
        if (!pRes->HasCapacityCurve())//keep same rows - make inert equations
        {
          col_ind[0]=GetDVColumnInd(DV_RSLACK ,_aResIndices[p]); row_val[0]=1.0;  RHS=0.0;
          retval = lp_lib::add_constraintex(pLinProg,1,row_val,col_ind,ROWTYPE_EQ,RHS);
          IncrementAndSetRowName(pLinProg,rowcount,"reserv_Q_D"+to_string(pSB->GetID()));

          lprow[p]=lp_lib::get_Nrows(pLinProg);
          h_iter[p]=h_old;
        }
        else /* Capacity curve ALWAYS enforced, even when (especially when?) SD curve is disabled */
        {
          //------------------------------------------------------------------------
          //   Qout <= Qout_guess + dQ/dh * (h-h_guess) 
          //------------------------------------------------------------------------
          double h_guess=h_old; //first guess - h unchanged
          double Q_guess;

          Q_guess = pRes->GetMaxDischargeFromStage (h_guess);
          dQdh    = pRes->GetMaxDischargeDerivative(h_guess);
          h_iter[p]=h_guess;
          upperswap(dQdh,0.0001);  

          col_ind[0]=GetDVColumnInd(DV_QOUTRES ,_aResIndices[p]); row_val[0]=1.0;
          col_ind[1]=GetDVColumnInd(DV_DSTAGE  ,_aResIndices[p]); row_val[1]=-dQdh;
          col_ind[2]=GetDVColumnInd(DV_DSTAGE2 ,_aResIndices[p]); row_val[2]=+dQdh;
          col_ind[3]=GetDVColumnInd(DV_RSLACK  ,_aResIndices[p]); row_val[3]=-1.0;

          RHS       =Q_guess-dQdh*(h_guess-h_old);

          retval = lp_lib::add_constraintex(pLinProg,4,row_val,col_ind,ROWTYPE_LE,RHS);
          ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding stage discharge constraint F (capacity curve)",RUNTIME_ERR);
          IncrementAndSetRowName(pLinProg,rowcount,"reserv_Q_C"+to_string(pSB->GetID()));

          lprow[p]=lp_lib::get_Nrows(pLinProg);

        }
      }
    }
  }

  // Reservoir Capacity Curves
  // ----------------------------------------------------------------


  // Environmental Minimum Flow Goals
  // ----------------------------------------------------------------
  d=0;
  double minQ;
  const double ENV_FLOW_PENALTY=1e6;
  s=firstEnvFlowSlackIndex;
  for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
  {
    p  =pModel->GetOrderedSubBasinIndex(pp);
    pSB=pModel->GetSubBasin(p);

    if (pSB->IsEnabled() && pSB->HasEnviroMinFlow())
    {
      minQ=pSB->GetEnviroMinFlow(t);
      //------------------------------------------------------------------------
      // Q - e+ <= Qmin                   - i.e., e+ > 0 for all nonviolate flows, e+==Q if Qmin=0
      //------------------------------------------------------------------------
      col_ind[0]=GetDVColumnInd(DV_QOUT,_aSBIndices[p]);    row_val[0]=+1.0;
      col_ind[1]=GetDVColumnInd(DV_SLACK,s);                row_val[1]=-1.0;
      RHS       =minQ;

      retval = lp_lib::add_constraintex(pLinProg,2,row_val,col_ind,ROWTYPE_LE,RHS);
      ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding environmental flow goal A",RUNTIME_ERR);
      IncrementAndSetRowName(pLinProg,rowcount,"envMin_A"+to_string(pSB->GetID()));

      //------------------------------------------------------------------------
      // 10^6 * e+ >= (sum of upstream D) - if e+ is zero, min flow is violated, therefore shutting down upstream delivery
      //                                    if e+ > zero, min flow is not violated, so upstream demand is allowed
      //------------------------------------------------------------------------
      col_ind[0]=GetDVColumnInd(DV_SLACK,s);                row_val[0]=ENV_FLOW_PENALTY;

      i=1;
      for (int dd = 0; dd<_aUpCount[p];dd++)
      {
        col_ind[i]=GetDVColumnInd(DV_DELIVERY,_aUpstreamDemands[p][dd]);
        row_val[i]=-1.0;
        i++;
      }

      RHS=0.0;

      retval = lp_lib::add_constraintex(pLinProg,i,row_val,col_ind,ROWTYPE_GE,RHS);
      ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding environmental flow goal B",RUNTIME_ERR);
      IncrementAndSetRowName(pLinProg,rowcount,"envMin_B"+to_string(pSB->GetID()));

      s++;
    }
  }

  // Return flow constraints
  // ----------------------------------------------------------------
  r=0;
  for (int d = 0; d < _nDemands; d++) {
    if (_pDemands[d]->HasReturnFlow())
    {
      //------------------------------------------------------------------------
      // R - frac*D <=0
      //------------------------------------------------------------------------
      frac=_pDemands[d]->GetReturnFlowFraction();
      col_ind[0]=GetDVColumnInd(DV_DELIVERY,d); row_val[0]=-frac;
      col_ind[1]=GetDVColumnInd(DV_RETURN  ,r); row_val[1]=+1.0;

      RHS=0.0;

      retval = lp_lib::add_constraintex(pLinProg,2,row_val,col_ind,ROWTYPE_LE,RHS);
      ExitGracefullyIf(retval==0,"SolveManagementProblem::Error adding return flow constraint",RUNTIME_ERR);

      IncrementAndSetRowName(pLinProg,rowcount,"return_"+to_string(_pDemands[d]->GetDemandID()));
      r++;
    }
  }

  // user-specified constraints / goals
  // ----------------------------------------------------------------
  for (int i = 0; i < _nNonLinVars; i++) {
    int j=_pNonLinVars[i]->DV_index;
    _pNonLinVars[i]->guess_val=_pDecisionVars[j]->value; //update guesses of non-linear variables - start from previous time step
  }
  for (int i = 0; i < _nGoals; i++)
  {
    _pGoals[i]->is_nonlinear=false;
    if (_pGoals[i]->active_regime!=DOESNT_EXIST){
      _pGoals[i]->is_nonlinear = _pGoals[i]->pOperRegimes[_pGoals[i]->active_regime]->pExpression->has_nonlin;
    }
    AddConstraintToLP( i, _pGoals[i]->active_regime, pLinProg, tt, col_ind, row_val,false,DOESNT_EXIST);
    IncrementAndSetRowName(pLinProg,rowcount,_pGoals[i]->name);
    lpgoalrow[i]=lp_lib::get_Nrows(pLinProg);
  }

  // ----------------------------------------------------------------
  // ITERATIVELY SOLVE OPTIMIZATION PROBLEM WITH LP_SOLVE
  // ----------------------------------------------------------------

  int     ctyp;
  int     nrows  =lp_lib::get_Nrows   (pLinProg);
  int     ncols  =lp_lib::get_Ncolumns(pLinProg);
  double *soln   =new double [_nDecisionVars];
  double *constr =new double [nrows];
  if (_aSolverResiduals==NULL){ //TODO: problem: this needs to be max nrows
    _aSolverResiduals=new double [nrows]; _nSolverResiduals=nrows;
    _aSolverRowNames =new string [nrows];
  }

  string dumpfile     =Options.output_dir+"/lp_solve_dump.txt";

  lp_lib::set_add_rowmode(pLinProg, FALSE);    //must be turned off once model goals/constraints and obj function are added
  lp_lib::set_minim      (pLinProg);           //ensures this is treated as a minimization probleme
  lp_lib::set_verbose    (pLinProg,IMPORTANT);

  int    nInfeasibleIters=0;
  bool   lastInfeasible;
  int    iter=0;
  double norm;
  do
  {
    // ----------------------------------------------------------------
    // Solve the LP problem!
    // ----------------------------------------------------------------
    lp_lib::unscale    (pLinProg); //required because we adjust the matrix iteratively
    lp_lib::set_scaling(pLinProg, SCALE_CURTISREID+SCALE_EQUILIBRATE+SCALE_INTEGERS);

    //lp_lib::set_scaling(pLinProg,SCALE_NONE);
    //lp_lib::set_scaling(pLinProg, SCALE_CURTISREID);  //May wish to look for scaling improvements
    //lp_lib::set_scaling(pLinProg, SCALE_GEOMETRIC + SCALE_EQUILIBRATE + SCALE_INTEGERS +SCALE_DYNUPDATE);
    //lp_lib::set_break_numeric_accuracy(pLinProg, 1e-6);
    //lp_lib::set_basiscrash(pLinProg, CRASH_MOSTFEASIBLE);
    //lp_lib::set_verbose(pLinProg, DETAILED); //FOR DEBUGGING - BUT THIS IS WAY WAY TOO MUCH INFO
    //lp_lib::set_epspivot(pLinProg, 1e-9);
    //lp_lib::set_epsel(pLinProg, 1e-9);
    //lp_lib::set_epslevel(pLinProg, EPS_MEDIUM);

    retval = lp_lib::solve(pLinProg);

    if (retval!=OPTIMAL)
    {
      if (_do_debug_level>0){ cout<<"LP instability found."<<endl; }
      nInfeasibleIters++;
      lastInfeasible=true;
      aInfeasHist[iter]=true;
    }
    else{
      lastInfeasible=false;
      aInfeasHist[iter]=false;
    }

    // update decision variables
    // ----------------------------------------------------------------
    lp_lib::get_variables  (pLinProg,soln  );
    lp_lib::get_constraints(pLinProg,constr); //constraint matrix * soln


    double sum=0;
    for(int i = 0; i < _nDecisionVars; i++) {
      sum+=soln[i];
    }
    if(fabs(sum)<REAL_SMALL) {
      retval=NUMFAILURE;
    }
    if (retval!=NUMFAILURE)
    {
      for (int i=0;i<_nDecisionVars;i++){
        dDV[i]=(soln[i]-_pDecisionVars[i]->value);
        _pDecisionVars[i]->value=soln[i];
      }

      // Extract solver residuals-  should be near zero everywhere
      // ----------------------------------------------------------------
      for (int j=0;j<nrows;j++)
      {
        _aSolverRowNames [j]=to_string(lp_lib::get_row_name(pLinProg,j+1));
        _aSolverResiduals[j]=constr[j]-lp_lib::get_rh(pLinProg,j+1); // LHS-RHS for each goal/constraint

        ctyp=lp_lib::get_constr_type(pLinProg,j+1);
        if (ctyp==LE){upperswap(_aSolverResiduals[j],0.0); }
        if (ctyp==GE){lowerswap(_aSolverResiduals[j],0.0); _aSolverResiduals[j]*=-1; }
      }
    }

    // handle solve error
    // ----------------------------------------------------------------
    if ((retval!=OPTIMAL) && (nInfeasibleIters>1)) //Only complain if we run into infeasibility more than once this tstep
    {
      if ((Options.soft_convergence) && (retval==NUMFAILURE)) { return; } // THE 'DO NOTHING' STRATEGY (WORKS PRETTY WELL :))

//solid 14-yr old discussion here on strategies for non-convergence https://lp-solve.yahoogroups.narkive.com/wdApmSVe/problems-with-infeasibility
      string code="";
      if      (retval==INFEASIBLE   ){code="INFEASIBLE"; }
      else if (retval==SUBOPTIMAL   ){code="SUBOPTIMAL"; }
      else if (retval==DEGENERATE   ){code="DEGENERATE"; }
      else if (retval==ACCURACYERROR){code="ACCURACY ERROR"; }
      else if (retval==NUMFAILURE   ){code="NUMERICAL FAILURE"; }

      cout<<"============================================================="<<endl;
      cout<<"LP SOLVE CANNOT SOLVE OPTIMIZATION PROBLEM"                   <<endl;
      cout<<"============================================================="<<endl;
      cout<<"Diagnostics:"<<endl;
      cout<<"  lp_lib::solve error code: "<<retval<<" ("<<code<<")"<<endl;
      cout<<"  lp accuracy: "<<lp_lib::get_accuracy(pLinProg)<<endl;
      cout<<"  date: "<<tt.date_string << endl;
      cout<<"  loop iteration: "<<iter+1<<" of "<<_maxIterations<<endl;

      cout<<"  Problematic Constraints? (largest residuals): "<<endl;
      for (int j=0;j<nrows;j++)
      {
        if (fabs(_aSolverResiduals[j])>REAL_SMALL)
        cout<<"   >"<<_aSolverRowNames[j] << " " << _aSolverResiduals[j] << endl;
      }

      cout<<" Iteration Sequence: "<<endl;
      cout<<"   >infeasible?: "; for (int i = 0; i <= iter; i++) { cout << aInfeasHist[i] << " "; }cout << endl;
      for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
      {
        p   =pModel->GetOrderedSubBasinIndex(pp);

        if (pModel->GetSubBasin(p)->GetReservoir()!=NULL){
          long long SBID=pModel->GetSubBasin(p)->GetID();
          double sill_ht=pModel->GetSubBasin(p)->GetReservoir()->GetSillElevation(nn);
          double lastflow=pModel->GetSubBasin(p)->GetReservoir()->GetOutflowRate();
          double laststage=pModel->GetSubBasin(p)->GetReservoir()->GetResStage();
          double minstage=pModel->GetSubBasin(p)->GetReservoir()->GetDryStage();
          ahiterHist[p][iter]=h_iter[p];
          aQiterHist[p][iter]=Q_iter[p];
          aBinHist  [p][iter]=-2;
          cout << "   >Q " << SBID << ": "<<lastflow<<" (last) "; for (int i = 0; i <= iter; i++) { cout << aQiterHist[p][i] << " "; }cout << endl;
          cout << "   >h " << SBID << ": "<<laststage<<" (last) "; for (int i = 0; i <= iter; i++) { cout << setprecision(10)<<ahiterHist[p][i] << " "; }cout << endl;
          //cout << "   >B " << SBID << ": "; for (int i = 0; i <= iter; i++) { cout <<   aBinHist[p][i] << " "; }cout << endl;
          cout << "   >Sill ht "<< SBID<<": "<< sill_ht<< " diff: "<< h_iter[p]-sill_ht<<endl;

          if (fabs(h_iter[p] - sill_ht) < 0.001) {
          cout << "   > DIAGNOSIS: VERY CLOSE TO SILL: PROBLEM LAKE IS "<<SBID<<endl;
          }
          if(laststage<=minstage){
          cout<< "    > DIAGNOSIS: LAKE/RESERVOIR DRYING OUT: PROBLEM LAKE IS "<<SBID<<endl;
          }
        }
      }

      cout<<" Changes in decision variables: "<<endl;
      for (int i=0;i<_nDecisionVars;i++){
        cout<< "   > "<<_pDecisionVars[i]->name<<" "<< dDV[i]<<" "<<_pDecisionVars[i]->value<<endl;
      }
      char dump[256];
      dump[0] = '\0';
      strcpy(dump, dumpfile.c_str());
      lp_lib::print_debugdump(pLinProg,dump);

      /*cout << " Current basis:  " << endl;
      int *basis=new int [nrows+ncols+1];
      get_basis(pLinProg, basis, 1);
      for (int i=0;i<=nrows+ncols;i++){
        cout<< "   >B"<<i<<" "<< basis[i]<<endl;
      }
      delete [] basis;*/

      WriteLPSubMatrix(pLinProg,"overconstrained_lp_matrix.csv",Options);

      lp_lib::delete_lp(pLinProg);
      ExitGracefully("SolveManagementProblem: unable to find optimal solution. Problem is over-constrained. Remove or adjust management constraints.",RUNTIME_ERR);
    }
    if (_do_debug_level==2)//EXTREME OUTPUT!! - last valid lp
    {
      WriteLPSubMatrix(pLinProg,"lp_matrix.csv",Options);
    }

    // grab and store improved estimate of reservoir stage + flow diversion
    // ----------------------------------------------------------------
    double  value;
    dv_type typ;
    double relax=0.0;
    double *Qsol=new double [pModel->GetNumSubBasins()];
    double *Rsol=new double [pModel->GetNumSubBasins()];
    if (nInfeasibleIters>0){relax=0.05;} //THIS SEEMS TO BE WORKING!
    for (int i=0;i<_nDecisionVars;i++)
    {
      p     = _pDecisionVars[i]->p_index;
      value = _pDecisionVars[i]->value;
      typ   = _pDecisionVars[i]->dvar_type;

      if      ((typ == DV_STAGE) || (typ==DV_QOUT)  || (typ==DV_QOUTRES) || (typ==DV_RSLACK))
      {
        pSB =pModel->GetSubBasin(p);
        pRes=pSB->GetReservoir();
        Qobs=_pModel->GetObservedFlow(p,nn);
        assimilating = ((Options.assimilate_flow) && (pSB->UseInFlowAssimilation()) && (Qobs!=RAV_BLANK_DATA));
        //if (typ == DV_STAGE) {
        //  value+=pRes->GetDryStage();
        //}
        if ((pSB->IsEnabled()) && (pRes!=NULL) && ((!_aDisableSDCurve[p]) ||  _aRevertToSDCurve[p]) && (!assimilating))
        {
          if      (typ == DV_STAGE)  {ahiterHist[p][iter]=h_iter[p]; h_iter[p]=(1.0-relax)*value+(relax)*h_iter[p];  }
          else if (typ == DV_QOUT )  {aQiterHist[p][iter]=Q_iter[p]; Q_iter[p]=(1.0-relax)*value+(relax)*Q_iter[p];  }
          else if (typ == DV_QOUTRES){Qsol[p]=value; }
          else if (typ == DV_RSLACK ){Rsol[p]=value; }
        }
        else {
          if      (typ == DV_STAGE)  {ahiterHist[p][iter]=h_iter[p];   }
          else if (typ == DV_QOUT )  {aQiterHist[p][iter]=Q_iter[p];   }
          else if (typ == DV_QOUTRES){Qsol[p]=value; }
          else if (typ == DV_RSLACK ){Rsol[p]=value; }
        }
      }

    }

    /*RDEBUG << tt.model_time << "," << iter << ",";
    for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
    {
      p   =pModel->GetOrderedSubBasinIndex(pp);
      pSB =pModel->GetSubBasin(p);

      long long SBID=pSB->GetID();
      if ((pSB->IsEnabled()) && (pSB->GetReservoir() != NULL))
      {
        pRes=pSB->GetReservoir();
        double Q_guess=pRes->GetDischargeFromStage(ahiterHist[p][iter],nn);
        dQdh   =pRes->GetStageDischargeDerivative(ahiterHist[p][iter],nn);
        RDEBUG<<setprecision(10)<<ahiterHist[p][iter]<<","<<Q_guess<<","<<dQdh<<",";

        RDEBUG<<h_iter[p]<<","<<Qsol[p]<<","<<Rsol[p]<<",";
      }
    }
    RDEBUG<<endl;*/
    delete [] Qsol;
    delete [] Rsol;

    // Calculate Non-linear solver residual
    // sum of squared relative changes
    // ----------------------------------------------------------------
    norm=0.0;
    int N=0;
    double val;
    for (int i=0;i<_nDecisionVars;i++)
    {
      if ((typ == DV_STAGE) || (typ == DV_QOUT)) {
        val=_pDecisionVars[i]->value;
        if (val==0){val=1.0;}
        norm+=dDV[i]*dDV[i]/val/val; N++;
      }
    }
    for (int j = 0; j < _nNonLinVars; j++) {
      int i=_pNonLinVars[j]->DV_index;
      val=_pDecisionVars[i]->value;
      if (val==0){val=1.0;}
      norm+=dDV[i]*dDV[i]/val/val; N++;
    }
    norm=sqrt(norm)/N;

    //lp_lib::unscale(pLinProg);

    // update lp matrix for iterative solution of stage-discharge curve
    // ----------------------------------------------------------------
    int    hcol,hcol2;
    double Q_guess,h_guess;
    for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
    {
      p   =pModel->GetOrderedSubBasinIndex(pp);
      pSB =pModel->GetSubBasin(p);
      pRes=pSB->GetReservoir();

      Qobs=_pModel->GetObservedFlow(p,nn);
      assimilating = ((Options.assimilate_flow) && (pSB->UseInFlowAssimilation()) && (Qobs!=RAV_BLANK_DATA));

      if ((pSB->IsEnabled()) && (pRes!=NULL) && (!assimilating)){
        if (((!_aDisableSDCurve[p]) ||  _aRevertToSDCurve[p]) ) //standard iterative solution to stage-discharge
        {
          h_old    =pRes->GetResStage();
          upperswap(h_old,pRes->GetDryStage()+0.001); //otherwise, instantaneous violation of system of equations

          h_guess=h_iter[p];
          Q_guess=pRes->GetDischargeFromStage      (h_guess,nn);
          dQdh   =pRes->GetStageDischargeDerivative(h_guess,nn);
          Adt    =pRes->GetSurfaceAreaFromStage(h_guess)/Options.timestep/SEC_PER_DAY;
          upperswap(dQdh,0.0001);

          hcol   =GetDVColumnInd(DV_DSTAGE  ,_aResIndices[p]);
          hcol2  =GetDVColumnInd(DV_DSTAGE2 ,_aResIndices[p]);

          //updates linearized stage-discharge equations
          RHS=Q_guess-dQdh*(h_guess-h_old);
          lp_lib::set_mat(pLinProg,lprow[p]  ,hcol, -dQdh);
          lp_lib::set_mat(pLinProg,lprow[p]  ,hcol2,+dQdh);
          lp_lib::set_rh (pLinProg,lprow[p]  ,RHS);

          //updates mass balance equation to update area
          lp_lib::set_mat(pLinProg,lplakerow[p],hcol ,+Adt);
          lp_lib::set_mat(pLinProg,lplakerow[p],hcol2,-Adt);
        }
        else if (pRes->HasCapacityCurve())
        {
          h_old    =pRes->GetResStage();
          upperswap(h_old,pRes->GetDryStage()+0.001); //otherwise, instantaneous violation of system of equations

          h_guess=h_iter[p];
          Q_guess = pRes->GetMaxDischargeFromStage (h_guess);
          dQdh    = pRes->GetMaxDischargeDerivative(h_guess);
          upperswap(dQdh,0.0001);  

          RHS       =Q_guess-dQdh*(h_guess-h_old);

          lp_lib::set_rh (pLinProg,lprow[p],RHS);
        }
      }
    }

    // update lp matrix for iterative solution of flow diversions
    // ----------------------------------------------------------------
    int    junk;
    double div_Q,sum_diverted;
    for (int pp = 0; pp<pModel->GetNumSubBasins(); pp++)
    {
      p   =pModel->GetOrderedSubBasinIndex(pp);
      pSB =pModel->GetSubBasin(p);
      if (pSB->GetNumDiversions()>0)
      {
        div_Q=0;
        sum_diverted=0;
        Q_guess=Q_iter[p];
        for(int i=0;i<pSB->GetNumDiversions();i++)
        {
          div_Q=pSB->GetDiversionFlow(i,Q_guess,Options,tt,junk);
          sum_diverted+=div_Q;
        }

        RHS=lp_lib::get_rh(pLinProg,lpsbrow[p]);

        RHS+=(sum_diverted-aDivGuess[p]);
        aDivGuess[p]=sum_diverted;

        lp_lib::set_rh (pLinProg,lpsbrow[p],RHS);
      }
    }

    // update lp matrix for iterative solution of user-specified goals/constraints
    // ----------------------------------------------------------------------------
    for (int j = 0; j < _nNonLinVars; j++) {
      int i=_pNonLinVars[j]->DV_index;
      _pNonLinVars[j]->guess_val=(_relaxCoeff)*_pDecisionVars[i]->value+(1.0-_relaxCoeff)*_pNonLinVars[j]->guess_val;
    }
    for (int i = 0; i < _nGoals; i++) {
      if ((_pGoals[i]->is_nonlinear) && (_pGoals[i]->active_regime!=DOESNT_EXIST)) {
        AddConstraintToLP( i, _pGoals[i]->active_regime, pLinProg, tt, col_ind, row_val,true,lpgoalrow[i]);
      }
    }
    // adjust workflow variables to respond to non-linear DVs
    // ----------------------------------------------------------------------------
    UpdateWorkflowVariables(tt,Options,1);

    //lp_lib::reset_basis(pLinProg); //JRC: may have value here

    iter++;
  } while ((iter<_maxIterations));/*end iteration loop*/

  lp_lib::delete_lp(pLinProg);

  delete [] soln;
  delete [] constr;
  delete [] aDivert;
  delete [] aDivGuess;

  delete [] col_ind;
  delete [] row_val;
  delete [] dDV;
  delete [] h_iter;
  delete [] Q_iter;
  delete [] lprow;
  delete [] lpsbrow;
  delete [] lplakerow;
  delete [] lpgoalrow;
  delete [] aInfeasHist;
  for (p = 0; p < _pModel->GetNumSubBasins(); p++) {
    delete [] aQiterHist[p]; delete [] ahiterHist[p]; delete [] aBinHist[p];
  }
  delete [] aQiterHist;
  delete [] ahiterHist;
  delete [] aBinHist;

  //RDEBUG.close();
  //set state variables corresponding to decision variables
  // SHOULD REALLY ONLY UPDATE DELIVERY, RES_EXTRACT, AND RESERVOIR OUTFLOW - ADD SWITCH TO HAVE OPT MODEL GENERATE STATE VARS OR REGULAR RAVEN SETUP?
  // ----------------------------------------------------------------
  double  value;
  dv_type typ;
  int     ii;

  for (int i=0;i<_nDecisionVars;i++)
  {
    p     = _pDecisionVars[i]->p_index;
    value = _pDecisionVars[i]->value;
    typ   = _pDecisionVars[i]->dvar_type;

    if      (typ == DV_QOUT) {}//do nothing; recalculated by base Raven routing
    else if (typ == DV_STAGE){}//do nothing; recalculated by base Raven reservoir routing
    else if (typ == DV_USER) {}//doesn't influence hydrologic model
    else if (typ == DV_QOUTRES)
    {
      if (_aDisableSDCurve[p]){ // no need to report if this is handled properly by Raven default solver
        pModel->GetSubBasin(p)->GetReservoir()->SetOptimizedOutflow(value);
      }
    }
    else if (typ == DV_DELIVERY)
    {
      d =_pDecisionVars[i]->loc_index;
      ii=_pDecisionVars[i]->dem_index;

      _aDelivery   [d] =value;
      _aCumDelivery[d]+=value*(Options.timestep*SEC_PER_DAY);

      if (tt.julian_day==_pDemands[d]->GetCumulDeliveryDate()){
        _aCumDelivery[d]=0.0;
      }

      //_pDemands[d]->SetDeliveredDemand(ii);
      if (!_pDemands[d]->IsReservoirDemand()){
        pModel->GetSubBasin(p)->AddToDeliveredDemand(ii,value);
      }
      else {
        pModel->GetSubBasin(p)->GetReservoir()->AddToDeliveredDemand(ii, value);
      }
    }
    else if (typ == DV_RETURN)
    {
      ii=_pDecisionVars[i]->dem_index;
      d =_pDecisionVars[i]->loc_index; //d is stored in loc_index, instead of r

      if (p!=DOESNT_EXIST){// here, p is index of *recipient* subbasin
        pModel->GetSubBasin(p)->AddToReturnFlow(value);
      }
      else {
        //todo: add irrigation support
        //pModel->AddIrrigation(value,_pDemands[d]->GetIrrigationHRUGroup());
      }
      //pDemands[d]->RecordReturnFlow(value);
      if (_pDemands[d]->IsReservoirDemand()) {
        pModel->GetSubBasinByID(_pDemands[d]->GetSubBasinID())->GetReservoir()->RecordReturnFlow(ii,value); //UGH this is ugly - this could really be tamed by storing with Demand
      }
      else{
        pModel->GetSubBasinByID(_pDemands[d]->GetSubBasinID())->RecordReturnFlow(ii,value);
      }
      demand_penalty_sum+=value;
    }
    else if (typ == DV_SLACK)
    {
      s = _pDecisionVars[i]->loc_index;
      _aSlackValues[s]=value;
    }
  }


#endif
}

//////////////////////////////////////////////////////////////////
/// \brief Write output file headers
/// \details Called prior to simulation (but after initialization) from CModel::Initialize()
/// \param &Options [in] Global model options information
//
void CDemandOptimizer::WriteOutputFileHeaders(const optStruct &Options)
{
  CSubBasin *pSB;

  // ManagementOptimization.csv
  //--------------------------------------------------------
  string tmpFilename=FilenamePrepare("ManagementOptimization.csv",Options);
  _MANOPT.open(tmpFilename.c_str());
  if (_MANOPT.fail()){
    ExitGracefully(("CModel::WriteOutputFileHeaders: unable to open output file "+tmpFilename+" for writing.").c_str(),FILE_OPEN_ERR);
  }

  _MANOPT<<"time,date,hour";
  for (int i=0;i<_nDecisionVars;i++){
    if ((_pDecisionVars[i]->p_index == DOESNT_EXIST) &&
        ((_pDecisionVars[i]->dvar_type!=DV_SLACK) || (_do_debug_level>0))) { //user specified non-slack variable (slack included if debug>0)
       _MANOPT<<","<<_pDecisionVars[i]->name;
    }
    else{
      pSB=_pModel->GetSubBasin(_pDecisionVars[i]->p_index);
      if (pSB->IsGauged()){
        _MANOPT<<","<<_pDecisionVars[i]->name;
      }
    }
  }
  for (int i = 0; i < _nWorkflowVars; i++) {
    _MANOPT<<","<<_pWorkflowVars[i]->name;
  }
  _MANOPT<<endl;

  // GoalSatisfaction.csv
  //--------------------------------------------------------
  tmpFilename=FilenamePrepare("GoalSatisfaction.csv",Options);
  _GOALSAT.open(tmpFilename.c_str());
  if (_GOALSAT.fail()){
    ExitGracefully(("CModel::WriteOutputFileHeaders: unable to open output file "+tmpFilename+" for writing.").c_str(),FILE_OPEN_ERR);
  }
  _GOALSAT<<"time,date,hour";
  for (int i = 0; i < _nGoals; i++) {
    if (_pGoals[i]->is_goal) {
      _GOALSAT<<","<<_pGoals[i]->name+" penalty";
      _GOALSAT<<","<<_pGoals[i]->name+" regime";
    }
  }
  _GOALSAT<<endl;

}
//////////////////////////////////////////////////////////////////
/// \brief Writes minor output to file at the end of each timestep (or multiple thereof)
/// \param &Options [in] Global model options information
/// \param &tt [in] Local (model) time *at the end of* the pertinent time step
//
void CDemandOptimizer::WriteMinorOutput(const optStruct &Options,const time_struct &tt)
{
  CSubBasin *pSB;
  string usedate=tt.date_string;                   //refers to date and time at END of time step
  string usehour=DecDaysToHours(tt.julian_day);

  if (tt.model_time==0){return;}

  // ManagementOptimization.csv
  //--------------------------------------------------------
  _MANOPT<<tt.model_time <<","<<usedate<<","<<usehour;
  for (int i=0;i<_nDecisionVars;i++){
    if ((_pDecisionVars[i]->p_index == DOESNT_EXIST) &&
        ((_pDecisionVars[i]->dvar_type!=DV_SLACK) || (_do_debug_level>0))) { //user specified non-slack variable (slack included if debug>0)
       _MANOPT<<","<<_pDecisionVars[i]->value;
    }
    else{
      pSB=_pModel->GetSubBasin(_pDecisionVars[i]->p_index);
      if (pSB->IsGauged()){ //gauged basin or not associated with basin
        _MANOPT<<","<<_pDecisionVars[i]->value;
      }
    }
  }
  for (int i = 0; i < _nWorkflowVars; i++) {
    _MANOPT<<","<<_pWorkflowVars[i]->current_val;
  }
  _MANOPT<<endl;

  // GoalSatisfaction.csv
  //--------------------------------------------------------
  // All slack values reported should be positive
  // each entry represents the magnitude of a goal violation, expressed in m3/s
  // for environmental flow goals, for instance, this is E-Q if Q<E, 0 otherwise
  bool   include_pen=false;
  double pen;
  double mult=1.0;

  _GOALSAT<<tt.model_time <<","<<usedate<<","<<usehour;

  //first slack terms are due to environmental flow constraints (_nEnviroFlowGoals)

  int s=_nEnviroFlowGoals; //this is first index of user-specified slack variable

  for (int i = 0; i < _nGoals; i++)
  {
    mult=1.0;
    if (_pGoals[i]->is_goal)
    {
      if (include_pen){mult=_pGoals[i]->penalty_over*_pGoals[i]->units_correction;}
      if (_pGoals[i]->pOperRegimes[0]->pExpression->compare != COMPARE_LESSTHAN){mult*=-1.0; }

      pen = mult*_aSlackValues[s];
      s++;
      if (_pGoals[i]->pOperRegimes[0]->pExpression->compare == COMPARE_IS_EQUAL)
      {
        mult=1.0;
        if (include_pen){mult=_pGoals[i]->penalty_under*_pGoals[i]->units_correction;}
        pen+=mult*_aSlackValues[s];
        s++;
      }
      _GOALSAT<<","<<pen;

      //print active operating regime
      if (!_pGoals[i]->conditions_satisfied)
      {
        _GOALSAT<<",INACTIVE";
      }
      else {
        string active_regime;
        active_regime=_pGoals[i]->pOperRegimes[_pGoals[i]->active_regime]->reg_name;
        _GOALSAT<<","<<active_regime;
      }
    }
  }
  _GOALSAT<<endl;

  // OptimizationResidual.csv
  //--------------------------------------------------------
  if (_do_debug_level > 0)
  {
    //Header must be written during simulation because row names don't exist until lp solver build
    if (fabs(tt.model_time - Options.timestep)<PRETTY_SMALL)
    {
      string tmpFilename=FilenamePrepare("OptimizationResidual.csv",Options);
      _RESID.open(tmpFilename.c_str());
      if (_RESID.fail()){
        ExitGracefully(("CModel::WriteOutputFileHeaders: unable to open output file "+tmpFilename+" for writing.").c_str(),FILE_OPEN_ERR);
      }
      _RESID<<"time,date,hour";
      for (int i = 0; i < _nSolverResiduals; i++) {
        _RESID<<","<<_aSolverRowNames[i];
      }
      _RESID<<endl;
    }

    _RESID<<tt.model_time <<","<<usedate<<","<<usehour;
    for (int i = 0; i < _nSolverResiduals; i++) {
      _RESID<<","<<_aSolverResiduals[i];
    }
    _RESID<<endl;
  }
}
//////////////////////////////////////////////////////////////////
/// \brief writes necessary content to .rvc file
//
void   CDemandOptimizer::WriteMajorOutput      (ofstream &RVC)
{
  for (int i=0;i<_nWorkflowVars;i++){
    RVC<<":WorkflowVar "<<_pWorkflowVars[i]->name<<" "<<_pWorkflowVars[i]->current_val<<endl;
  }
  for (int p=0;p<_pModel->GetNumSubBasins();p++){
    if (_pModel->GetSubBasin(p)->IsEnabled()){
      RVC<<":BasinFlowHist "<< p<<",";
      for(int i=0; i<_nHistoryItems;i++)   { RVC<<_aQhist[_aSBIndices[p]][i]<<","; }RVC<<endl;
      if (_pModel->GetSubBasin(p)->GetReservoir()!=NULL)
      {
        RVC<<":ReservoirInflowHist "<< p<<",";
        for(int i=0; i<_nHistoryItems;i++) { RVC<<_aIhist[_aSBIndices[p]][i]<<","; }RVC<<endl;
        RVC<<":ReservoirStageHist "<< p<<",";
        for(int i=0; i<_nHistoryItems;i++) { RVC<<_ahhist[_aSBIndices[p]][i]<<","; }RVC<<endl;
        RVC<<":ReservoirAreaHist "<< p<<",";
        for(int i=0; i<_nHistoryItems;i++) { RVC<<_aAhist[_aSBIndices[p]][i]<<","; }RVC<<endl;
      }
      RVC<<endl;
    }
  }
}

//////////////////////////////////////////////////////////////////
/// \brief Closes output file streams
/// \details after end of simulation from Main() or in ExitGracefully; All file streams are opened in WriteOutputFileHeaders() routine
//
void CDemandOptimizer::CloseOutputStreams()
{
  if (   _MANOPT.is_open()){   _MANOPT.close();}
  if (  _GOALSAT.is_open()){  _GOALSAT.close();}
  if (    _RESID.is_open()){    _RESID.close();}
}
//////////////////////////////////////////////////////////////////
/// \brief writes lp matrix to file in useful .csv format
/// \details used in debugging
/// file should not include full path and should end in .csv
//
#ifdef _LPSOLVE_
void CDemandOptimizer::WriteLPSubMatrix(lp_lib::lprec* pLinProg,string file, const optStruct &Options) const
{
  ofstream LPMAT;
  string filename=FilenamePrepare(file,Options);
  LPMAT.open(filename);
  if(LPMAT.fail()) {
    ExitGracefully(("CDemandOptimizer::WriteLPSubMatrix: Unable to open output file "+filename+" for writing.").c_str(),FILE_OPEN_ERR);
  }
  int nrows,ncols;
  nrows=lp_lib::get_Nrows   (pLinProg);
  ncols=lp_lib::get_Ncolumns(pLinProg);

  LPMAT<<"rowname,";
  for (int i = 0; i < ncols; i++) {
    LPMAT<<lp_lib::get_col_name(pLinProg,i+1)<<",";
  }
  LPMAT<<"compare,RHS,,prevLHS,test"<<endl;

  string comp;
  REAL *val=new REAL [ncols+1];
  double sumprod;
  double RHS;
  bool bo=false;
  for (int j=0; j<=nrows; j++)
  {
    sumprod=0.0;
    LPMAT<<lp_lib::get_row_name(pLinProg,j)<<",";
    lp_lib::get_row(pLinProg,j,val);
    RHS=lp_lib::get_rh(pLinProg,j);
    for (int i = 0; i < ncols; i++) {
      LPMAT<<val[i+1]<<",";
      sumprod+=val[i+1]*_pDecisionVars[i]->value; //LHS vector
    }
    int ctype=lp_lib::get_constr_type(pLinProg,j);
    if      (ctype==1){comp="<="; bo = (sumprod <=RHS+RHS*1e-5+REAL_SMALL); }
    else if (ctype==2){comp=">="; bo = (sumprod >=RHS-RHS*1e-5+REAL_SMALL); }
    else if (ctype==3){comp="=="; bo = (fabs(sumprod-RHS)/fabs(0.5*(RHS+sumprod))<0.01) || ((RHS+sumprod)==0.0); }

    LPMAT<<comp<<",";
    LPMAT<<RHS<<",";
    LPMAT<<","<<sumprod<<",";
    if (bo){LPMAT<<"TRUE";}
    else   {LPMAT<<"FALSE"; }
    LPMAT<< endl;
  }
  LPMAT<<endl;
  LPMAT<<"last_solution,";
  for (int i=0;i<_nDecisionVars;i++){
    LPMAT<<_pDecisionVars[i]->value<<",";
  }
  LPMAT<<endl;
  LPMAT<<"lower_boundLP,";
  for (int i=0; i<_nDecisionVars;i++) {
    LPMAT<<lp_lib::get_lowbo(pLinProg,i+1)<<",";
  }
  LPMAT<<endl;
  LPMAT<<"upper_boundLP,";
  for (int i=0; i<_nDecisionVars;i++) {
    LPMAT<<lp_lib::get_upbo(pLinProg,i+1)<<",";
  }
  LPMAT<<endl;

  LPMAT.close();
  delete [] val;
}
#endif
//////////////////////////////////////////////////////////////////
/// \brief Provides end warnings
/// \details after end of simulation from Main()
//
void CDemandOptimizer::Closure(const optStruct &Options)
{
  string warn;
  for (int j = 0; j < _nGoals; j++) {
    int nConditions=0;
    for (int k = 0; k < _pGoals[j]->nOperRegimes; k++) {
      nConditions+=_pGoals[j]->pOperRegimes[k]->nConditions;
    }

    if (!(_pGoals[j]->ever_satisfied) && (nConditions>0)) {
      warn="CDemandOptimizer::Closure: constraint/goal ["+to_string(j)+"] "+_pGoals[j]->name+" was never activated during simulation, as none of its conditions were ever met.";
      WriteWarning(warn,Options.noisy);
    }
  }

}
