CD1MalePBPK.code <- '
$PROB
# CD-1 male mouse PBPK model (single oral dose, C7 HFPO-TA)

$PARAM @annotated
BW        : 0.033   : kg            : Body weight (33 g)
Htc       : 0.45    :               : Hematocrit
QCC       : 16.5    : L/h/kg^.75    : Cardiac output (plasma)
QLC       : 0.161   :               : Liver
QKC       : 0.091   :               : Kidney
QFC       : 0.015   :               : Fat
VLC       : 0.055   :               : Liver
VKC       : 0.017   :               : Kidney
VFC       : 0.068   :               : Fat
VPlasC    : 0.049   : L/kg          : Plasma
VFilC     : 0.0017  : L/kg          : Renal filtrate
VGIC      : 0.03    : L/kg          : GI total volume
Free      : 0.02    :               : Unbound fraction in plasma
PL        : 2.2     :               : Liver/plasma
PK        : 1.05    :               : Kidney/plasma
PF        : 0.04    :               : Fat/plasma
PRest     : 1.5     :               : Rest/plasma
K0C       : 0.09     : 1/h·kg^-0.25  : Gastric absorption
KabsC     : 21.95    : 1/h·kg^-0.25  : Intestinal absorption
KunabsC   : 1.36e-11 : 1/h·kg^-0.25  : Unabsorbed to feces
KbileC    : 0.0322   : 1/h·kg^-0.25  : Biliary excretion
KurineC   : 5.11     : 1/h·kg^-0.25  : Urinary excretion
GEC       : 0.54     : 1/h·kg^0.25   : Gastric emptying
GFRC                : 59      : L/h/kg kidney : GFR (reference female mouse)
Vmax_baso_invitro   : 393.45  : pmol/mg/min   : Basolateral Vmax (in vitro)
Km_baso             : 27.2    : mg/L          : Basolateral Km
Vmax_apical_invitro : 4185    : pmol/mg/min   : Apical Vmax (in vitro)
Km_apical           : 52.3    : mg/L          : Apical Km
RAFbaso             : 3.99    :               : Basolateral RAF
RAFapi              : 2.81    :               : Apical RAF
Kdif                : 4.6e-5  : L/h           : Passive diffusion (PTC ↔ plasma)
KeffluxC            : 1.6     : 1/h·kg^-0.25  : PTC → plasma efflux
protein             : 2.0e-6  : mg protein/PTC: Protein per PTC
VPTCC               : 1.35e-4 : L/g kidney    : PTC volume coefficient
MW                  : 396.06  : g/mol         : Molecular weight (unit conversion)

mgL2ppb   : 1e3     : ppb per mg/L : Water: 1 mg/L = 1000 ppb
mgkg2ppb  : 1e3     : ppb per mg/kg: Solid: 1 mg/kg = 1000 ppb

Uflow     : 0.002/24  : L/h  : Urine flow (2 mL/day)
Fflow     : 0.0006/24 : kg/h : Feces flow (0.6 g/day)

$MAIN
double VL    = VLC * BW;
double VK    = VKC * BW;
double VF    = VFC * BW;
double VPlas = VPlasC * BW;
double VFil  = VFilC * BW;

double VKb  = VK * 0.16;

double MK_g = VK * 1000.0;   // kidney mass (g)
double VPTC = VPTCC * MK_g;

double VGI = VGIC * BW;

double QC = QCC * pow(BW,0.75) * (1 - Htc);
double QL = QLC * QC;
double QK = QKC * QC;
double QF = QFC * QC;
double QRest = QC - (QL + QK + QF);

#define SCALE(x) ((x) * pow(BW,-0.25))
double GE     = GEC * pow(BW,-0.25);
double K0     = SCALE(K0C);
double Kabs   = SCALE(KabsC);
double Kunabs = SCALE(KunabsC);
double Kbile  = SCALE(KbileC);
double Kurine = SCALE(KurineC);
double Kefflux= SCALE(KeffluxC);
#undef SCALE

double MK_kg = MK_g / 1000.0;
double GFR   = GFRC * MK_kg;        // L/h

double PTCN = 6.0e7 * MK_g;

double Vmax_baso_cell   = Vmax_baso_invitro   * RAFbaso * protein * 60.0 * (MW/1e9); // mg/h
double Vmax_apical_cell = Vmax_apical_invitro * RAFapi  * protein * 60.0 * (MW/1e9); // mg/h
double Vmax_baso   = Vmax_baso_cell   * PTCN;
double Vmax_apical = Vmax_apical_cell * PTCN;

$INIT @annotated
AST        : 0     : mg : Stomach
ASI        : 0     : mg : Small intestine
APlas      : 0     : mg : Plasma
AL         : 0     : mg : Liver
AKb        : 0     : mg : Renal plasma
APTC       : 0     : mg : PTC
AFil       : 0     : mg : Filtrate
AF         : 0     : mg : Fat
ARest      : 0     : mg : Rest
Aurine     : 0     : mg : Urine (cumulative)
Afeces     : 0     : mg : Feces (cumulative)
AabsST     : 0     : mg : Gastric absorption (cum)
AabsSI     : 0     : mg : Intestinal absorption (cum)
AUC_CPlas  : 0     : mg·L^-1·h : Plasma AUC

$ODE
// Concentrations (mg/L)
double CPlas      = APlas / (VPlas + 1e-10);
double CPlas_free = CPlas * Free;

double CL         = AL  / (VL   + 1e-10);
double CKb        = AKb / (VKb  + 1e-10);
double CK         = CKb * PK;
double CF         = (VF>0 ? AF/VF : 0);
double VRest      = (0.93*BW) - (VL + VK + VF + VPlas);
double CRest      = ARest / (VRest + 1e-10);
double CPTC       = (VPTC>0 ? APTC/VPTC : 0);
double CFil       = (VFil>0 ? AFil/VFil : 0);
double CGI        = (VGI>0 ? (AST+ASI)/(VGI+1e-10) : 0);

double CVL    = CL/PL;
double CVK    = CKb;
double CVF    = CF/PF;
double CVRest = CRest/PRest;

// Rates (mg/h)
double CKb_free = CKb * Free;
double RA_baso   = (Vmax_baso   * CKb_free)/(Km_baso   + CKb_free + 1e-12);
double RA_apical = (Vmax_apical * CFil    )/(Km_apical + CFil     + 1e-12);
double Rdif      = Kdif   * (CKb - CPTC);
double RAefflux  = Kefflux* APTC;

double RCI       = GFR * CPlas_free;

double RPTC   = Rdif + RA_baso - RA_apical - RAefflux;
double RFil   = RCI - RA_apical - Kurine * AFil;
double RKb    = QK*(CPlas - CVK) - RCI - Rdif - RA_baso + RAefflux;
double Rurine = Kurine * AFil;

double RST    = -K0*AST - GE*AST;
double RabsST =  K0*AST;
double RSI    =  GE*AST - Kabs*ASI - Kunabs*ASI;
double RabsSI =  Kabs*ASI;

double RL     = QL*(CPlas - CVL) - Kbile*AL + RabsST + RabsSI;
double RF     = QF*(CPlas - CVF);
double RRest  = QRest*(CPlas - CVRest);
double Rfeces = Kbile*AL + Kunabs*ASI;

// ODEs
dxdt_AST        = RST;
dxdt_ASI        = RSI;
dxdt_AabsST     = RabsST;
dxdt_AabsSI     = RabsSI;

dxdt_APTC       = RPTC;
dxdt_AFil       = RFil;
dxdt_AKb        = RKb;
dxdt_Aurine     = Rurine;

dxdt_AL         = RL;
dxdt_AF         = RF;
dxdt_ARest      = RRest;

dxdt_APlas      = (QL*CVL + QK*CVK + QF*CVF + QRest*CVRest - QC*CPlas) + RAefflux;

dxdt_Afeces     = Rfeces;

dxdt_AUC_CPlas  = CPlas;

// Mass balance (mg)
double MBAL = AST + ASI + APlas + AL + AKb + APTC + AFil + AF + ARest + Aurine + Afeces - 0.033;

$TABLE
capture Plasma     = CPlas;
capture Liver      = CL;
capture Kidney     = CK;
capture Fat        = CF;
capture Rest       = CRest;
capture GI         = CGI;
capture Urine      = Aurine;
capture Feces      = Afeces;
capture MassBal    = MBAL;

capture Plasma_ppb = CPlas * mgL2ppb;
capture Liver_ppb  = CL    * mgL2ppb;
capture Kidney_ppb = CK    * mgL2ppb;
capture Fat_ppb    = CF    * mgL2ppb;
capture Rest_ppb   = CRest * mgL2ppb;
capture GI_ppb     = CGI   * mgL2ppb;

double Rurine_tbl = Kurine * AFil;                 // mg/h
double Rfeces_tbl = Kbile*AL + Kunabs*ASI;         // mg/h

double Curine_mgL  = Rurine_tbl / Uflow;           // mg/L
double Cfeces_mgkg = Rfeces_tbl / Fflow;           // mg/kg

capture UrineConc_ppb = Curine_mgL  * mgL2ppb;
capture FecesConc_ppb = Cfeces_mgkg * mgkg2ppb;
'
