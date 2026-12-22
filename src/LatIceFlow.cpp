/*----------------------------------------------------------------
Raven Library Source Code
Copyright (c) 2008-2026 the Raven Development Team
------------------------------------------------------------------
CmvLatIceFlow - simulates lateral flow of glacier ice
----------------------------------------------------------------*/
#include "RavenInclude.h"
#include "HydroProcessABC.h"
#include "IceFlow.h"
#include "LatConnect.h"

/*****************************************************************
   Constructor/Destructor
------------------------------------------------------------------
*****************************************************************/

CmvLatIceFlow::CmvLatIceFlow(CModel *pModel)
                   : CLateralExchangeProcessABC(LAT_ICE_FLOW, pModel)
{
  _pLatConnect=NULL;
  _nLatConnect=0;
  _aInitGlacierHeight=NULL;
  DynamicSpecifyConnections(0); // purely lateral flow, no vertical
}

//////////////////////////////////////////////////////////////////
/// \brief Implementation of the default destructor
//
CmvLatIceFlow::~CmvLatIceFlow()
{
}
//////////////////////////////////////////////////////////////////
/// \brief Copies connnection array - called during RVH file read
//
void CmvLatIceFlow::AddConnectionArray(CLatConnect **pConnections, const int nConnections)
{
  _nLatConnect=nConnections;

  _pLatConnect=new CLatConnect *[_nLatConnect];
  for (int n=0; n<_nLatConnect;n++){
    _pLatConnect[n]=new CLatConnect(*pConnections[n]);
  }
}
bool sortByElevation(const CHydroUnit *pA,const CHydroUnit *pB)
{
  return (pA->GetElevation() > pB->GetElevation());
}
//////////////////////////////////////////////////////////////////
/// \brief Initialization (prior to solution)
//
void CmvLatIceFlow::Initialize()
{
  // Calculate the number of lateral connections
  // All subbasins which include at least one glacier HRU get an array of lateral connections
  /*bool *found;
  found=new bool[_pModel->GetNumSubBasins()];
  for (int p=0;p<_pModel->GetNumSubBasins();p++){
    found[p]=false;
  }
  for (int p=0;p<_pModel->GetNumSubBasins();p++){
    for (int k=0;k<_pModel->GetSubBasin(p)->GetNumHRUs();k++){
      if (_pModel->GetSubBasin(p)->GetHRU(k)->GetHRUType()==HRU_GLACIER){
        found[p]=true;
      }
    }
    if (found[p]){
      _nLatConnections+=(_pModel->GetSubBasin(p)->GetNumHRUs()-1);
    }
  }

  // Allocate memory for the arrays
  _kFrom    = new int[_nLatConnections];
  _kTo      = new int[_nLatConnections];
  _iFromLat = new int[_nLatConnections];
  _iToLat   = new int[_nLatConnections];

  int iGlacierIce=_pModel->GetStateVarIndex(GLACIER_ICE);

  // Initialize the arrays using the methods from CLatConnect
  int q=0;
  for (int p=0;p<_pModel->GetNumSubBasins();p++)
  {
    if (found[p])
    {
      int nHRUs=_pModel->GetSubBasin(p)->GetNumHRUs();
      const CHydroUnit **sortHRUs=new CHydroUnit const *[nHRUs];

      for (int k=0;k<nHRUs;k++) //sort from high elev to low elev
      {
        sortHRUs[k]=_pModel->GetSubBasin(p)->GetHRU(k);
      }

      sortPointerArray<CHydroUnit>(sortHRUs,nHRUs,sortByElevation);

      for (int k=0;k<nHRUs-1;k++)
      {
        _kFrom   [q] = sortHRUs[k  ]->GetGlobalIndex();
        _kTo     [q] = sortHRUs[k+1]->GetGlobalIndex();

        cout<<" connection : "<<sortHRUs[k]->GetHRUID()<<" (elev= "<<sortHRUs[k]->GetElevation()<<") to "<<sortHRUs[k+1]->GetHRUID()<<" (elev= "<<sortHRUs[k+1]->GetElevation()<<")"<<endl;
        _iFromLat[q] = iGlacierIce;
        _iToLat  [q] = iGlacierIce;
        q++;
      }
      delete [] sortHRUs;
    }
  }
  delete [] found;
*/

  if ((_nLatConnect==0) || (_pLatConnect==NULL)){
    ExitGracefully("CmvLatIceFlow::Initialize(): no lateral connections specified. Missing the :LateralConnections command?",BAD_DATA_WARN);
    return;
  }

  // Calculate the number of lateral connections
  _nLatConnections = _nLatConnect;

  // Allocate memory for the arrays
  _kFrom    = new int[_nLatConnections];
  _kTo      = new int[_nLatConnections];
  _iFromLat = new int[_nLatConnections];
  _iToLat   = new int[_nLatConnections];

  int iGlacierIce=_pModel->GetStateVarIndex(GLACIER_ICE);

  // Initialize the arrays using the methods from CLatConnect
  long long ID1,ID2;

  for (int q = 0; q < _nLatConnections; q++)
  {
    ID1=_pLatConnect[q]->GetSourceHRUID();
    ID2=_pLatConnect[q]->GetRecipientHRUID();

    _kFrom   [q] = _pModel->GetHRUByID(ID1)->GetGlobalIndex();
    _kTo     [q] = _pModel->GetHRUByID(ID2)->GetGlobalIndex();

    _iFromLat[q] = iGlacierIce;
    _iToLat  [q] = iGlacierIce;
  }

}
//////////////////////////////////////////////////////////////////
/// \brief Initialization (prior to solution, after reading initial conditions)
// store initial glacier bottom for all HRUs
//
void CmvLatIceFlow::InitializePostRVC(const optStruct &Options)
{
  int iGlacierIce=_pModel->GetStateVarIndex(GLACIER_ICE);

  _aInitGlacierHeight=new double [_pModel->GetNumHRUs()];
  for (int k=0;k<_pModel->GetNumHRUs();k++){
    _aInitGlacierHeight[k]=(DENSITY_WATER/DENSITY_ICE)*_pModel->GetHydroUnit(k)->GetStateVarValue(iGlacierIce);
  }
}
//////////////////////////////////////////////////////////////////
/// \brief Sets reference to participating state variables
/// \param se_type [in] Model of soil evaporation used
/// \param *aSV [out] Array of state variable types needed by soil evaporation algorithm
/// \param *aLev [out] Array of level of multilevel state variables (or DOESNT_EXIST, if single level)
/// \param &nSV [out] Number of state variables required by soil evaporation algorithm (size of aSV[] and aLev[] arrays)
//
void CmvLatIceFlow::GetParticipatingStateVarList(sv_type *aSV, int *aLev, int &nSV)
{
    nSV = 0;
    // user specified 'from' & 'to' compartment, Levels - not known before construction
}

void CmvLatIceFlow::GetParticipatingParamList(string *aP, class_type *aPC, int &nP) const
{
    nP = 0;
}

//////////////////////////////////////////////////////////////////
/// \brief returns lateral exchange rates (mm/d) between from and to HRU/SV combinations
/// \param **state_vars [in] 2D array of current state variables [nHRUs][nSVs]
/// \param **pHRUs [in] array of pointers to HRUs
/// \param &Options [in] Global model options information
/// \param &tt [in] Specified point at time at which this accessing takes place
/// \param *exchange_rates [out] Rate of loss from "from" compartment [mm-km2/day]
//
void CmvLatIceFlow::GetLateralExchange(const double *const *state_vars,
                                            const CHydroUnit *const *pHRUs,
                                            const optStruct &Options,
                                            const time_struct &tt,
                                            double *exchange_rates) const
{
  //because HRUs are sorted from high elev to low, 'from' and 'to' are directed downhill, not necessarily in flow direction
  double stor_from,stor_to,Afrom,Ato;
  double elev_from,elev_to;   //elevation is actually *initial* elevation, including glacier cover, as consistent with most DEMs
  double gelev_from,gelev_to; //ground elevation, [masl]
  double Hfrom,Hto;           //Glacier ice thickness [m]

  const double A=2.4e-24;     //Pa^-3 s^-1, from Cuffey and Paterson (2010)
  const int    n=3;           //Glen's flow law exponent
  double distance,slope,H,velocity,surf_grad,width;

  int iGlacierIce=_pModel->GetStateVarIndex(GLACIER_ICE);

  double *stor=new double [_pModel->GetNumHRUs()];
  for(int k=0; k<_pModel->GetNumHRUs(); k++)
  {
    stor[k] =state_vars[k][iGlacierIce];
  }

  for(int q=0; q<_nLatConnections; q++)
  {
    if (!pHRUs[_kFrom[q]]->IsEnabled()){continue;}
    if (!pHRUs[_kTo  [q]]->IsEnabled()){continue;}

    stor_from =stor [_kFrom[q]];
    stor_to   =stor [_kTo  [q]];
    Afrom     =pHRUs[_kFrom[q]]->GetArea();
    Ato       =pHRUs[_kTo  [q]]->GetArea();
    elev_from =pHRUs[_kFrom[q]]->GetElevation();
    elev_to   =pHRUs[_kTo  [q]]->GetElevation();
    gelev_from=elev_from-_aInitGlacierHeight[_kFrom[q]]/MM_PER_METER; //estimate of bottom of glacier height
    gelev_to  =elev_to  -_aInitGlacierHeight[_kTo  [q]]/MM_PER_METER;
    Hfrom     =stor_from/MM_PER_METER*(DENSITY_WATER/DENSITY_ICE);    //height, in m
    Hto       =stor_to  /MM_PER_METER*(DENSITY_WATER/DENSITY_ICE);

    distance=_pLatConnect[q]->GetWeight(); //distance between centroids, in m

    surf_grad=((Hto+gelev_to)-(Hfrom+gelev_from))/distance; //[m/m]

    slope=surf_grad;

    if (slope>0){slope=min(slope, 0.3);} //restriction 
    else        {slope=max(slope,-0.3);}

    //if (surf_grad<0){H=Hfrom;}else{H=Hto;  }
    H=0.5*(Hfrom+Hto); //alternative option

    //width, in m
    width=0.5*(Afrom+Ato)/(distance/M_PER_KM);       //[km] assumes roughly equal sized rectangles
    width=min(min(width,2*sqrt(Afrom)),2*sqrt(Ato)); //[km] handles largely disproportionate areas
    width*=M_PER_KM;                                 //[m]

    velocity = ((2*A)/(n+2))*pow(DENSITY_ICE*GRAVITY*fabs(slope),n)*pow(H,n+1)*SEC_PER_DAY; //[m/d]

    if (slope!=0.0){velocity*=(-slope)/fabs(slope);} //to get direction of flow right (opposite gradient)

    exchange_rates[q]=velocity*width*H*MM_PER_METER; //[mm-km2/d]

    //cant flip the surface gradient 
    if (exchange_rates[q]>0){exchange_rates[q]=min(exchange_rates[q],(Hfrom*MM_PER_METER-(gelev_to-gelev_from)*MM_PER_METER-stor_to  )*Ato  /Options.timestep);}
    else                    {exchange_rates[q]=max(exchange_rates[q],(Hto  *MM_PER_METER+(gelev_to-gelev_from)*MM_PER_METER-stor_from)*Afrom/Options.timestep);}

    //can't remove more than is there
    if (exchange_rates[q]>0){exchange_rates[q]=min(exchange_rates[q],+stor_from*Afrom/Options.timestep);}
    else                    {exchange_rates[q]=max(exchange_rates[q],-stor_to  *Ato  /Options.timestep);}

    //cout<<"velocity: "<<velocity<<" m/d fl:"<<distance<<" m "<<surf_grad<<" m/m H:"<<H<<" m"<<_aInitGlacierHeight[_kFrom[q]]<<" "<<_aInitGlacierHeight[_kTo[q]]<<" "<<elev_from<<" "<<elev_to<<endl;
    //cout<<" velcalc: v:"<<velocity<<" w:"<<width<<" H:"<<H<<" "<<velocity*width*H*MM_PER_METER<< " "<<len_from<<" "<<len_to<<" "<<slope<<endl;
    //cout<<"ICEFLOW: "<<q<<" "<<_kFrom[q]<<" "<<_kTo[q]<<" dist:"<<distance<<" Af:"<<Afrom<<" At:"<<Ato<<" W(m):"<<width<<" ht:"<<H<<" v:"<<velocity<<" s:"<<slope<<" "<<exchange_rates[q]<<endl;
    //cout<<"         "<<q<<" sfr:"<<stor_from/MM_PER_METER<<" sto:"<<stor_to/MM_PER_METER<<endl; 
// 
    //update local history of storage
    stor[_kFrom[q]]-=exchange_rates[q]/Afrom*Options.timestep;
    stor[  _kTo[q]]+=exchange_rates[q]/Ato  *Options.timestep;

  }
  delete [] stor;
  //ExitGracefully("TESTING ",STUB);
}
