CD1MalePBPK_Rest3.code <- '
$PROB
# CD-1 male mouse PBPK model (single oral dose, C7 HFPO-TA)
# Rest-of-body subdivided into three compartments

$PARAM @annotated
BW        : 0.033   : kg            : Body weight
Htc       : 0.45    :               : Hematocrit
QCC       : 16.5    : L/h/kg^.75    : Cardiac output (plasma)

QLC       : 0.161   :               : Liver flow fraction
QKC       : 0.091   :               : Kidney flow fraction
QFC       : 0.015   :               : Fat flow fraction

VLC       : 0.055   :               : Liver volume fraction
VKC       : 0.017   :               : Kidney volume fraction
VFC       : 0.068   :               : Fat volume fraction
VPlasC    : 0.049   : L/kg          : Plasma volume
VFilC     : 0.0017  : L/kg          : Filtrate volume
VGIC      : 0.03    : L/kg          : GI volume

Free      : 0.02    :               : Unbound fraction
PL        : 2.2     :               : Liver/plasma
PK        : 1.05    :               : Kidney/plasma
PF        : 0.04    :               : Fat/plasma
PRest     : 1.5     :               : Mean Rest/plasma

VRest1f   : 0.3333  :               : Rest1 volume fraction
VRest2f   : 0.3333  :               : Rest2 volume fraction
VRest3f   : 0.3334  :               : Rest3 volume fraction

QRest1f   : 0.3333  :               : Rest1 flow fraction
QRest2f   : 0.3333  :               : Rest2 flow fraction
QRest3f   : 0.3334  :               : Rest3 flow fraction

dRest     : 0.50    :               : PRest heterogeneity amplitude

K0C       : 0.09     : 1/h·kg^-0.25  : Gastric absorption
KabsC     : 21.95    : 1/h·kg^-0.25  : Intestinal absorption
KunabsC   : 1.36e-11 : 1/h·kg^-0.25  : Unabsorbed to feces
KbileC    : 0.0322   : 1/h·kg^-0.25  : Biliary excretion
KurineC   : 5.11     : 1/h·kg^-0.25  : Urinary excretion
GEC       : 0.54     : 1/h·kg^0.25   : Gastric emptying

GFRC                : 59      : L/h/kg kidney : GFR
Vmax_baso_invitro   : 393.45  : pmol/mg/min   : Basolateral Vmax
Km_baso             : 27.2    : mg/L          : Basolateral Km
Vmax_apical_invitro : 4185    : pmol/mg/min   : Apical Vmax
Km_apical           : 52.3    : mg/L          : Apical Km
RAFbaso             : 3.99    :               : Basolateral RAF
RAFapi              : 2.81    :               : Apical RAF
Kdif                : 4.6e-5  : L/h           : Passive diffusion
KeffluxC            : 1.6     : 1/h·kg^-0.25  : PTC efflux

protein             : 2.0e-6  : mg protein/PTC
VPTCC               : 1.35e-4 : L/g kidney
MW                  : 396.06  : g/mol

mgL2ppb   : 1e3     : ppb per mg/L
mgkg2ppb  : 1e3     : ppb per mg/kg

Uflow     : 0.002/24  : L/h
Fflow     : 0.0006/24 : kg/h

$MAIN
double VL    = VLC * BW;
double VK    = VKC * BW;
double VF    = VFC * BW;
double VPlas = VPlasC * BW;
double VFil  = VFilC * BW;

double VKb  = VK * 0.16;

double MK_g = VK * 1000.0;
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
double GFR   = GFRC * MK_kg;

double PTCN = 6.0e7 * MK_g;

double Vmax_baso_cell   = Vmax_baso_invitro   * RAFbaso * protein * 60.0 * (MW/1e9);
double Vmax_apical_cell = Vmax_apical_invitro * RAFapi  * protein * 60.0 * (MW/1e9);
double Vmax_baso   = Vmax_baso_cell   * PTCN;
double Vmax_apical = Vmax_apical_cell * PTCN;

$INIT @annotated
AST        : 0 : mg
ASI        : 0 : mg
APlas      : 0 : mg
AL         : 0 : mg
AKb        : 0 : mg
APTC       : 0 : mg
AFil       : 0 : mg
AF         : 0 : mg
ARest1     : 0 : mg
ARest2     : 0 : mg
ARest3     : 0 : mg
Aurine     : 0 : mg
Afeces     : 0 : mg
AabsST     : 0 : mg
AabsSI     : 0 : mg
AUC_CPlas  : 0 : mg·L^-1·h

$ODE
double CPlas      = APlas / (VPlas + 1e-10);
double CPlas_free = CPlas * Free;

double CL   = AL  / (VL  + 1e-10);
double CKb  = AKb / (VKb + 1e-10);
double CK   = CKb * PK;
double CF   = (VF > 0 ? AF / VF : 0);

double CPTC = (VPTC > 0 ? APTC / VPTC : 0);
double CFil = (VFil > 0 ? AFil / VFil : 0);
double CGI  = (VGI  > 0 ? (AST + ASI) / (VGI + 1e-10) : 0);

double VRest_tot = (0.93*BW) - (VL + VK + VF + VPlas);
if(VRest_tot < 1e-12) VRest_tot = 1e-12;

double vsum = VRest1f + VRest2f + VRest3f;
if(vsum < 1e-12) vsum = 1.0;
double VRest1 = (VRest1f / vsum) * VRest_tot;
double VRest2 = (VRest2f / vsum) * VRest_tot;
double VRest3 = (VRest3f / vsum) * VRest_tot;

double qsum = QRest1f + QRest2f + QRest3f;
if(qsum < 1e-12) qsum = 1.0;
double QRest1 = (QRest1f / qsum) * QRest;
double QRest2 = (QRest2f / qsum) * QRest;
double QRest3 = (QRest3f / qsum) * QRest;

double CRest1 = ARest1 / (VRest1 + 1e-10);
double CRest2 = ARest2 / (VRest2 + 1e-10);
double CRest3 = ARest3 / (VRest3 + 1e-10);

double ARest_tot = ARest1 + ARest2 + ARest3;
double CRest     = ARest_tot / (VRest_tot + 1e-10);

double CVL = CL / PL;
double CVK = CKb;
double CVF = CF / PF;

double d_loc = dRest;
if(d_loc < 0.0)  d_loc = 0.0;
if(d_loc > 0.95) d_loc = 0.95;

double PRest1_loc = PRest * (1.0 - d_loc);
double PRest3_loc = PRest * (1.0 + d_loc);

double PRest2_loc = PRest;
if(VRest2 > 1e-12){
  PRest2_loc = (PRest*VRest_tot - VRest1*PRest1_loc - VRest3*PRest3_loc) / VRest2;
}
if(PRest2_loc < 1e-6) PRest2_loc = 1e-6;

double CVRest1 = CRest1 / PRest1_loc;
double CVRest2 = CRest2 / PRest2_loc;
double CVRest3 = CRest3 / PRest3_loc;

double CKb_free  = CKb * Free;
double RA_baso   = (Vmax_baso   * CKb_free)/(Km_baso   + CKb_free + 1e-12);
double RA_apical = (Vmax_apical * CFil    )/(Km_apical + CFil     + 1e-12);
double Rdif      = Kdif * (CKb - CPTC);
double RAefflux  = Kefflux * APTC;

double RCI = GFR * CPlas_free;

double RPTC   = Rdif + RA_baso - RA_apical - RAefflux;
double RFil   = RCI - RA_apical - Kurine * AFil;
double RKb    = QK*(CPlas - CVK) - RCI - Rdif - RA_baso + RAefflux;
double Rurine = Kurine * AFil;

double RST    = -K0*AST - GE*AST;
double RabsST =  K0*AST;
double RSI    =  GE*AST - Kabs*ASI - Kunabs*ASI;
double RabsSI =  Kabs*ASI;

double RL = QL*(CPlas - CVL) - Kbile*AL + RabsST + RabsSI;
double RF = QF*(CPlas - CVF);

double RRest1 = QRest1 * (CPlas - CVRest1);
double RRest2 = QRest2 * (CPlas - CVRest2);
double RRest3 = QRest3 * (CPlas - CVRest3);

double Rfeces = Kbile*AL + Kunabs*ASI;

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

dxdt_ARest1     = RRest1;
dxdt_ARest2     = RRest2;
dxdt_ARest3     = RRest3;

dxdt_APlas =
  (QL*CVL + QK*CVK + QF*CVF +
   QRest1*CVRest1 + QRest2*CVRest2 + QRest3*CVRest3
   - QC*CPlas) + RAefflux;

dxdt_Afeces     = Rfeces;
dxdt_AUC_CPlas  = CPlas;

double MBAL = AST + ASI + APlas + AL + AKb + APTC + AFil + AF +
              ARest1 + ARest2 + ARest3 + Aurine + Afeces - 0.033;

$TABLE
capture Plasma     = CPlas;
capture Liver      = CL;
capture Kidney     = CK;
capture Fat        = CF;
capture Rest       = CRest;

capture Rest1      = CRest1;
capture Rest2      = CRest2;
capture Rest3      = CRest3;

capture PRest1_eff = PRest1_loc;
capture PRest2_eff = PRest2_loc;
capture PRest3_eff = PRest3_loc;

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

double Rurine_tbl = Kurine * AFil;
double Rfeces_tbl = Kbile*AL + Kunabs*ASI;
double Curine_mgL  = Rurine_tbl / Uflow;
double Cfeces_mgkg = Rfeces_tbl / Fflow;

capture UrineConc_ppb = Curine_mgL  * mgL2ppb;
capture FecesConc_ppb = Cfeces_mgkg * mgkg2ppb;
'
