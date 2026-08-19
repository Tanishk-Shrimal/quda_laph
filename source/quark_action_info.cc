#include "quark_action_info.h"
#include "quda_info.h"

using namespace std;

namespace LaphEnv {

// For all fermion actions, we must have
//
//    ivalues[0]= 0,1, or 2   flavor
//                   0 = light u,d  1 = strange, 2 = charm
//    ivalues[1]= 0 or 1   temporal boundary conditions
//                   0 =antiperiodic   1 = periodic
//
//    rvalues[0] =  factor to multiply solution by (if want
//                   normalization different from quda)

// ************************************************************

QuarkActionInfo::QuarkActionInfo(const XMLHandler& xml_in)
{
 XMLHandler xmlr(xml_in, "QuarkActionInfo");
 string name;
 xmlread(xmlr,"Name",name,"QuarkActionInfo");
 if (name=="WILSON_CLOVER"){
    set_info_wilson_clover(xmlr);}
 else if (name=="NRQCD"){
    set_info_nrqcd(xmlr);}
 else{
    xmlreadfail(xmlr,"QuarkActionInfo","Unsupported name in QuarkActionInfo");}
}


     // copy constructor

QuarkActionInfo::QuarkActionInfo(const QuarkActionInfo& rhs)
                : svalues(rhs.svalues), ivalues(rhs.ivalues), 
                  rvalues(rhs.rvalues) {}

	
QuarkActionInfo& QuarkActionInfo::operator=(const QuarkActionInfo& rhs)
{
 svalues = rhs.svalues;
 ivalues = rhs.ivalues;
 rvalues = rhs.rvalues;
 return *this;
}


void QuarkActionInfo::checkEqual(const QuarkActionInfo& rhs) const
{
 if (!((*this)==rhs)){
    throw(std::invalid_argument("QuarkActionInfo contents do not match"));}
}


bool QuarkActionInfo::operator==(const QuarkActionInfo& rhs) const
{
 for (uint k=0;k<svalues.size();++k){
    if (svalues[k]!=rhs.svalues[k]){
       return false;}}
 for (uint k=0;k<ivalues.size();++k){
    if (ivalues[k]!=rhs.ivalues[k]){
       return false;}}
 for (uint k=0;k<rvalues.size();++k){
    if (std::abs(rvalues[k]-rhs.rvalues[k])>1e-12){
       return false;}}
 return true;
}


string QuarkActionInfo::output(int indent) const
{
 XMLHandler xmlh;
 output(xmlh);
 return xmlh.output(indent);
}


void QuarkActionInfo::output(XMLHandler& xmlout) const
{
 if (svalues[0]=="WILSON_CLOVER"){
    output_wilson_clover(xmlout);}
 else if (svalues[0]=="NRQCD"){
    output_nrqcd(xmlout);}
}


void QuarkActionInfo::setQudaInvertParam(QudaInvertParam& invParam) const
{
 if (svalues[0]=="WILSON_CLOVER"){
    setQudaInvertParam_wilson_clover(invParam);}
 else if (svalues[0]=="NRQCD"){
    setQudaInvertParam_nrqcd(invParam);}
}


// ****************************************************************

//    rvalues[0] =  factor to multiply solution by (if want
//                   normalization different from quda)
//    rvalues[1]= mass
//    rvalues[2]= kappa
//    rvalues[3]= anisotropy
//    rvalues[4]= clover coefficient space-space
//    rvalues[5]= clover coefficient space-time
//    rvalues[6]= tadpole coefficient
//    rvalues[7]= spatial Wilson coefficient r_s
//    rvalues[8]= temporal Wilson coefficient r_t
//    rvalues[9]= bare anisotropy xi_0
//    rvalues[10]= bare spatial derivative coefficient nu

//    ivalues[0]= 0, 1, or 2   flavor
//                   0 = light u,d  1 = strange, 2 = charm
//    ivalues[1]= 0 or 1   temporal boundary conditions
//                   0 =antiperiodic   1 = periodic

void QuarkActionInfo::set_info_wilson_clover(XMLHandler& xmlr)
{
 svalues.resize(1);
 ivalues.resize(2);
 rvalues.resize(11);
 svalues[0]="WILSON_CLOVER";
 bool calcmass=true;
 bool calckappa=true;
 if (xml_tag_count(xmlr,"Mass")==1){
    xmlread(xmlr,"Mass",rvalues[1],"QuarkActionInfo");
    calcmass=false;}
 if (xml_tag_count(xmlr,"Kappa")==1){
    xmlread(xmlr,"Kappa",rvalues[2],"QuarkActionInfo");
    calckappa=false;}
 if ((calcmass)&&(calckappa)){
    xmlreadfail(xmlr,"QuarkActionInfo","At least one of <Mass> or <Kappa> must be presented");}
 if (calcmass){
    rvalues[1]=0.5/rvalues[2]-4.0;}
 if (calckappa){
    rvalues[2]=0.5/(rvalues[1]+4.0);}
 rvalues[0]=1.0;
 xmlreadif(xmlr,"RescaleFactor",rvalues[0],"QuarkActionInfo");
 rvalues[3]=1.0;
 xmlreadif(xmlr,"Anisotropy",rvalues[3],"QuarkActionInfo");
 rvalues[9]=1.0;
 if (xml_tag_count(xmlr,"xi_0")==1)
    xmlread(xmlr,"xi_0",rvalues[9],"QuarkActionInfo");
 else if (xml_tag_count(xmlr,"Xi0")==1)
    xmlread(xmlr,"Xi0",rvalues[9],"QuarkActionInfo");
 rvalues[10]=(xml_tag_count(xmlr,"xi_0")==1 || xml_tag_count(xmlr,"Xi0")==1) ? rvalues[9]/rvalues[3] : 1.0/rvalues[3];
 if (xml_tag_count(xmlr,"nu")==1)
    xmlread(xmlr,"nu",rvalues[10],"QuarkActionInfo");
 rvalues[7]=rvalues[10];
 if (xml_tag_count(xmlr,"r_s")==1)
    xmlread(xmlr,"r_s",rvalues[7],"QuarkActionInfo");
 else if (xml_tag_count(xmlr,"rs")==1)
    xmlread(xmlr,"rs",rvalues[7],"QuarkActionInfo");
 rvalues[8]=1.0;
 if (xml_tag_count(xmlr,"r_t")==1)
    xmlread(xmlr,"r_t",rvalues[8],"QuarkActionInfo");
 else if (xml_tag_count(xmlr,"rt")==1)
    xmlread(xmlr,"rt",rvalues[8],"QuarkActionInfo");
 if (!calcmass)
    rvalues[2]=0.5/(rvalues[1]+rvalues[8]+3.0*rvalues[7]/rvalues[9]);
 if (std::abs(rvalues[3]-1.0)<1e-12){
    xmlread(xmlr,"clovCoeff",rvalues[4],"QuarkActionInfo");
    rvalues[5]=rvalues[4];}
 else{
    xmlread(xmlr,"clovCoeffSS",rvalues[4],"QuarkActionInfo");
    xmlread(xmlr,"clovCoeffST",rvalues[5],"QuarkActionInfo");}
 rvalues[6]=1.0;
 xmlreadif(xmlr,"Tadpole",rvalues[6],"QuarkActionInfo");
 string flavor;
 xmlread(xmlr,"Flavor",flavor,"QuarkActionInfo");
 if ((flavor=="light")||(flavor=="ud")||(flavor=="u")||(flavor=="d")||(flavor=="l")){
    ivalues[0]=0;}
 else if ((flavor=="s")||(flavor=="strange")){
    ivalues[0]=1;}
 else if ((flavor=="c")||(flavor=="charm")){
    ivalues[0]=2;}
 else{
    xmlreadfail(xmlr,"QuarkActionInfo","Invalid flavor");}
 ivalues[1]=0;
 string timebc;
 if (xmlreadif(xmlr,"TimeBC",timebc,"QuarkActionInfo")){
    if (timebc=="periodic"){
       ivalues[1]=1;}
    else if (timebc=="antiperiodic"){
       ivalues[1]=0;}
    else{
       xmlreadfail(xmlr,"QuarkActionInfo","Invalid temporal boundary condition");}}
}


void QuarkActionInfo::output_wilson_clover(XMLHandler& xmlout) const
{
 xmlout.set_root("QuarkActionInfo");
 string flavor=(ivalues[0]==0)?"ud":((ivalues[0]==1)?"s":"c");
 xmlout.put_child("Name","WILSON_CLOVER");
 xmlout.put_child("Flavor",flavor);
 xmlout.put_child("Mass",make_string(rvalues[1]));
 xmlout.put_child("Kappa",make_string(rvalues[2]));
 xmlout.put_child("Anisotropy",make_string(rvalues[3]));
 xmlout.put_child("xi_0",make_string(rvalues[9]));
 xmlout.put_child("nu",make_string(rvalues[10]));
 xmlout.put_child("r_s",make_string(rvalues[7]));
 xmlout.put_child("r_t",make_string(rvalues[8]));
 if (std::abs(rvalues[3]-1.0)<1e-12){
    xmlout.put_child("clovCoeff",make_string(rvalues[4]));}
 else{
    xmlout.put_child("clovCoeffSS",make_string(rvalues[4]));
    xmlout.put_child("clovCoeffST",make_string(rvalues[5]));}
 xmlout.put_child("Tadpole",make_string(rvalues[6]));
 string timebc=(ivalues[1]==0)?"antiperiodic":"periodic";
 xmlout.put_child("TimeBC",timebc);
}


// ****************************************************************

//    NRQCD storage:
//    rvalues[0] = solution rescale factor
//    rvalues[1] = bare heavy-quark mass
//    rvalues[2] = tadpole factor u0
//    rvalues[3] = c1
//    rvalues[4] = c4
//    rvalues[5] = c5
//    rvalues[6] = c6
//
//    ivalues[0] = flavor, conventionally charm/bottom-like heavy = 2
//    ivalues[1] = temporal boundary condition, 0 antiperiodic, 1 periodic
//    ivalues[2] = stability parameter n
//    ivalues[3] = symmetric evolution flag

void QuarkActionInfo::set_info_nrqcd(XMLHandler& xmlr)
{
 svalues.resize(1);
 ivalues.resize(4);
 rvalues.resize(7);
 svalues[0]="NRQCD";

 rvalues[0]=1.0;
 xmlread(xmlr,"Mass",rvalues[1],"QuarkActionInfo");
 rvalues[2]=1.0;
 xmlreadif(xmlr,"u0",rvalues[2],"QuarkActionInfo");
 rvalues[3]=0.0;
 rvalues[4]=0.0;
 rvalues[5]=0.0;
 rvalues[6]=0.0;
 xmlreadif(xmlr,"c1",rvalues[3],"QuarkActionInfo");
 xmlreadif(xmlr,"c4",rvalues[4],"QuarkActionInfo");
 xmlreadif(xmlr,"c5",rvalues[5],"QuarkActionInfo");
 xmlreadif(xmlr,"c6",rvalues[6],"QuarkActionInfo");

 ivalues[0]=2;
 string flavor;
 if (xmlreadif(xmlr,"Flavor",flavor,"QuarkActionInfo")){
    if ((flavor=="b")||(flavor=="bottom")||(flavor=="heavy")){
       ivalues[0]=3;}
    else if ((flavor=="c")||(flavor=="charm")){
       ivalues[0]=2;}
    else{
       xmlreadfail(xmlr,"QuarkActionInfo","Invalid NRQCD flavor");}}

 ivalues[1]=0;
 string timebc;
 if (xmlreadif(xmlr,"TimeBC",timebc,"QuarkActionInfo")){
    if (timebc=="periodic"){
       ivalues[1]=1;}
    else if (timebc=="antiperiodic"){
       ivalues[1]=0;}
    else{
       xmlreadfail(xmlr,"QuarkActionInfo","Invalid temporal boundary condition");}}

 ivalues[2]=2;
 if (xml_tag_count(xmlr,"n")==1){
    xmlread(xmlr,"n",ivalues[2],"QuarkActionInfo");}
 if (xml_tag_count(xmlr,"stability")==1){
    xmlread(xmlr,"stability",ivalues[2],"QuarkActionInfo");}

 bool symmetric=true;
 xmlreadif(xmlr,"symmetric",symmetric,"QuarkActionInfo");
 ivalues[3]=symmetric ? 1 : 0;

 if (rvalues[1]<=0.0){
    xmlreadfail(xmlr,"QuarkActionInfo","NRQCD Mass must be positive");}
 if (rvalues[2]<=0.0){
    xmlreadfail(xmlr,"QuarkActionInfo","NRQCD u0 must be positive");}
 if (ivalues[2]<1){
    xmlreadfail(xmlr,"QuarkActionInfo","NRQCD stability parameter must be positive");}
}


void QuarkActionInfo::output_nrqcd(XMLHandler& xmlout) const
{
 xmlout.set_root("QuarkActionInfo");
 string flavor=(ivalues[0]==3)?"bottom":"charm";
 xmlout.put_child("Name","NRQCD");
 xmlout.put_child("Flavor",flavor);
 xmlout.put_child("Mass",make_string(rvalues[1]));
 xmlout.put_child("u0",make_string(rvalues[2]));
 xmlout.put_child("n",make_string(ivalues[2]));
 xmlout.put_child("symmetric",make_string(ivalues[3]!=0));
 xmlout.put_child("c1",make_string(rvalues[3]));
 xmlout.put_child("c4",make_string(rvalues[4]));
 xmlout.put_child("c5",make_string(rvalues[5]));
 xmlout.put_child("c6",make_string(rvalues[6]));
 string timebc=(ivalues[1]==0)?"antiperiodic":"periodic";
 xmlout.put_child("TimeBC",timebc);
}


    // Use Dirac-Pauli spin basis

void QuarkActionInfo::setQudaInvertParam_wilson_clover(QudaInvertParam& invParam) const
{
 invParam.gamma_basis = QUDA_DIRAC_PAULI_GAMMA_BASIS;
// invParam.gamma_basis = QUDA_DEGRAND_ROSSI_GAMMA_BASIS;
 invParam.dirac_order = QUDA_DIRAC_ORDER;
 invParam.dslash_type = QUDA_CLOVER_WILSON_DSLASH;
 //invParam.dslash_type = QUDA_WILSON_DSLASH;
 //invParam.mass_normalization = QUDA_KAPPA_NORMALIZATION;
 invParam.mass_normalization = QUDA_MASS_NORMALIZATION;
 invParam.kappa = rvalues[2];
 // Anisotropy in XML is xi_0/nu. In QUDA, invParam.nu scales spatial hopping by nu/xi_0.
 invParam.nu = (std::abs(rvalues[9]) > 1e-12) ? (rvalues[10] / rvalues[9]) : 1.0;
 invParam.spatial_wilson = (std::abs(rvalues[9]) > 1e-12) ? (rvalues[7] / rvalues[9]) : rvalues[7];
 invParam.temporal_wilson = rvalues[8];
 invParam.use_rhq_coefficients = 1;
 invParam.mass = rvalues[1];
 invParam.clover_cpu_prec = QudaInfo::get_cpu_prec();
 invParam.clover_cuda_prec = QudaInfo::get_cuda_prec();
 invParam.clover_cuda_prec_sloppy = QudaInfo::get_cuda_prec_sloppy();
 invParam.clover_cuda_prec_refinement_sloppy = QudaInfo::get_cuda_prec_sloppy();
 invParam.clover_cuda_prec_precondition = QudaInfo::get_cuda_prec_sloppy();
 invParam.clover_cuda_prec_eigensolver = QudaInfo::get_cuda_prec_sloppy();
 invParam.clover_order = QUDA_PACKED_CLOVER_ORDER;
 invParam.clover_coeff = rvalues[4]*rvalues[2];
 invParam.clover_coeff_B = rvalues[4]*rvalues[2];
 invParam.clover_coeff_E = rvalues[5]*rvalues[2];
 invParam.clover_rho = 0.0;
// invParam.clover_csw = clover_csw;
// invParam.compute_clover_trlog = compute_clover_trlog ? 1 : 0;
 invParam.Ls = 1;    
 invParam.compute_clover = 1;
 invParam.compute_clover_inverse = 1;
 invParam.compute_clover_trlog = 1;
 invParam.clover_location = QUDA_CUDA_FIELD_LOCATION;
 invParam.struct_size = sizeof(invParam);
}


void QuarkActionInfo::setQudaInvertParam_nrqcd(QudaInvertParam& invParam) const
{
 invParam = newQudaInvertParam();
 invParam.gamma_basis = QUDA_DIRAC_PAULI_GAMMA_BASIS;
 invParam.dirac_order = QUDA_DIRAC_ORDER;
 invParam.cpu_prec = QudaInfo::get_cpu_prec();
 invParam.cuda_prec = QudaInfo::get_cuda_prec();
 invParam.cuda_prec_sloppy = QudaInfo::get_cuda_prec_sloppy();
 invParam.cuda_prec_refinement_sloppy = QudaInfo::get_cuda_prec_sloppy();
 invParam.cuda_prec_precondition = QudaInfo::get_cuda_prec_sloppy();
 invParam.cuda_prec_eigensolver = QudaInfo::get_cuda_prec();
 invParam.solution_type = QUDA_MAT_SOLUTION;
 invParam.solve_type = QUDA_DIRECT_SOLVE;
 invParam.matpc_type = QUDA_MATPC_INVALID;
 invParam.dagger = QUDA_DAG_NO;
 invParam.Ls = 1;
 invParam.num_src = 1;
 invParam.struct_size = sizeof(invParam);
}

  // ************************************************************
}
