#include "quark_smearing_handler.h"
#include "gluon_smearing_handler.h"
#include "field_ops.h"
#include "host_global.h"
#include "stop_watch.h"
#include "hdf5_laph_writer.h"
#if defined(USE_GSL_CBLAS)
#include "gsl_cblas.h"
#elif defined(USE_OPENBLAS)
#include "cblas.h"
#endif


using namespace std;

namespace LaphEnv {

 // **************************************************************
 // *                                                            *
 // *                                                            *
 // *           QuarkSmearingHandler implementation              *
 // *                                                            *
 // *                                                            *
 // **************************************************************


   // constructors

QuarkSmearingHandler::QuarkSmearingHandler()
     : uPtr(0), gSmearPtr(0), qSmearPtr(0),
       m_read_mode(true)
{
}

QuarkSmearingHandler::QuarkSmearingHandler(const GluonSmearingInfo& gluon_smearing,
                                           const GaugeConfigurationInfo& gauge,
                                           const QuarkSmearingInfo& quark_smearing,
                                           const string& smeared_quark_file_stub,
                                           bool read_mode)
{
 set_info(gluon_smearing,gauge,quark_smearing,smeared_quark_file_stub,read_mode);
}

void QuarkSmearingHandler::setInfo(const GluonSmearingInfo& gluon_smearing,
                                   const GaugeConfigurationInfo& gauge,
                                   const QuarkSmearingInfo& quark_smearing,
                                   const string& smeared_quark_file_stub,
                                   bool read_mode)
{
 clear();
 set_info(gluon_smearing,gauge,quark_smearing,smeared_quark_file_stub,read_mode);
}



void QuarkSmearingHandler::set_info(const GluonSmearingInfo& gluon_smearing,
                                    const GaugeConfigurationInfo& gauge,
                                    const QuarkSmearingInfo& quark_smearing,
                                    const string& smeared_quark_file_stub,
                                    bool read_mode)
{
 smearedQuarkFileStub=tidyNameOfFile(smeared_quark_file_stub);
 try{
    uPtr=new GaugeConfigurationInfo(gauge);
    gSmearPtr=new GluonSmearingInfo(gluon_smearing);
    qSmearPtr=new QuarkSmearingInfo(quark_smearing);}
 catch(const std::exception& xp){
    errorLaph("problem in setInfo in QuarkSmearingHandler");}

 m_read_mode=read_mode;
/*
 if (m_read_mode){
    uint mintime=uPtr->getMinTime();
    uint maxtime=uPtr->getMaxTime();
    FileListInfo files(smearedQuarkFileStub+"_time",
                       mintime,maxtime,false);
    try{ dh_ptr=new DataGetHandlerMFO<QuarkSmearingHandler,TimeKey,LevelKey,
                    LattField>(*this,files,"Laph--SmearedQuarkTimeFile",
                    "LaphEigenvectors");
       bool flag=false;
       for (uint tval=mintime;tval<=maxtime;tval++){
          if (dh_ptr->queryFile(TimeKey(tval))){ flag=true; break;}}
       if (flag)
          QDPIO::cout << "QuarkSmearingHandler file stub appears to be okay"<<endl;
       else{
          QDPIO::cout << "problem with QuarkSmearingHandler file stub: "<<smeared_quark_file_stub<<endl;
          QDP_abort(1);}}
  

         // read from file
    FileListInfo files(smearedQuarkFileStub+"_level",
                       0,qSmearPtr->getNumberOfLaplacianEigenvectors()-1,false);
   // if (!fileExists(files.getFileName(0))){
   //    files=nomfiles;}
    try{ 
       DataGetHandlerMF<QuarkSmearingHandler,LevelKey,LevelKey,LattField> DH(*this,
                 files,"Laph--SmearedQuarkLevelFile","LaphEigenvectors");
       if (DH.queryFile(LevelKey(0)))
          printLaph("QuarkSmearingHandler file stub appears to be okay");
       else{
          errorLaph(make_strf("problem with QuarkSmearingHandler file stub: %s",
                    smeared_quark_file_stub));}}
    catch(const std::exception& xp){ 
      errorLaph("unable to allocate data handler in QuarkSmearingHandler");}}
 else{
    dh_ptr=0;}  */
}

    // use this to increase the number of Laplacian eigenvectors allowed;
    // need inside QuarkHandler since smearing sub-handler is static.
/*
void QuarkSmearingHandler::updateSmearing(const QuarkSmearingInfo& quark_smearing)
{
 check_info_set("updateQuarkSmearingInfo");
 qSmearPtr->increaseUpdate(quark_smearing);
}
*/

QuarkSmearingHandler::~QuarkSmearingHandler()
{
 clear();
}


void QuarkSmearingHandler::clear()
{
 try{
    delete gSmearPtr;
    delete qSmearPtr;
    delete uPtr;} 
 catch(const std::exception& xp) {errorLaph("abort");}
 smearedQuarkFileStub.clear();
 gSmearPtr=0;
 qSmearPtr=0;
 uPtr=0;
}


           // access to the info

bool QuarkSmearingHandler::isInfoSet() const
{
 return ((gSmearPtr!=0)&&(uPtr!=0)&&(qSmearPtr!=0));
} 


   // check_mode = 0 means no check, 1 means check for read mode,
   // 2 means check for write mode

void QuarkSmearingHandler::check_info_set(const string& name, int check_mode) const
{
 if (!isInfoSet()){
    errorLaph(make_strf("error in QuarkSmearingHandler: must setInfo before calling %s",name));}
 if (check_mode==1){
    if (!m_read_mode){
       errorLaph(make_strf("error in QuarkSmearingHandler: must be in read mode when calling %s",name));}}
 else if (check_mode==2){
    if (m_read_mode){
       errorLaph(make_strf("error in QuarkSmearingHandler: must not be in read mode when calling %s",name));}}
}

const GluonSmearingInfo& QuarkSmearingHandler::getGluonSmearingInfo() const
{
 check_info_set("getGluonSmearingInfo");
 return *gSmearPtr;
}

const QuarkSmearingInfo& QuarkSmearingHandler::getQuarkSmearingInfo() const
{
 check_info_set("getQuarkSmearingInfo");
 return *qSmearPtr;
}

const GaugeConfigurationInfo& QuarkSmearingHandler::getGaugeConfigurationInfo() const
{
 check_info_set("getGaugeConfigurationInfo");
 return *uPtr;
}

const string& QuarkSmearingHandler::getSmearedQuarkFieldFileStub() const
{
 check_info_set("getSmearedQuarkFieldFileStub");
 return smearedQuarkFileStub;
}

void QuarkSmearingHandler::failure(const string& message)
{
 errorLaph(make_strf("%s in QuarkSmearingHandler",message));
}


// *******************************************************************************


           // Compute the Laph Eigenvectors simultaneously on all
           // time slices. Put results into HostGlobal and, if
           // requested, output to level files.

void QuarkSmearingHandler::computeLaphEigenvectors(
                             const LaphEigenSolverInfo& solver_info,
                             const string& smeared_gauge_file,
                             bool print_eigvals)
{
 check_info_set("computeLaphEigenvectors",2);

 StopWatch rolex,bulova;
 rolex.start();
 double iotime=0.0;

 int nTime = uPtr->getTimeExtent();
 int nEigvecs = qSmearPtr->getNumberOfLaplacianEigenvectors();

    // check to see if output files exist already
 for (int v=0;v<nEigvecs;++v){
    ostringstream oss;
    oss << smearedQuarkFileStub << "_level." << v;
    if (fileExists(oss.str())){
       printLaph(make_str("file ",oss.str()," already exists:\n",
                 " ... will not overwrite so computation aborted\n\n"));
       return;}}

   //   THIS IS A HACK UNTIL QUDA IS CHANGED
  if (!GB::theGaugeConfigIsSet(*uPtr)){ 
     printLaph("The gauge config has not been loaded and QUDA will barf");
     printLaph("Loading the gauge config to prevent the vomit");
     GaugeConfigurationHandler GHtemp(*uPtr);
     GHtemp.setData();
     GHtemp.copyDataToDevice();}



    // fire up the GluonSmearingHandler

 GluonSmearingHandler gHandler(*gSmearPtr,*uPtr,smeared_gauge_file);

 printLaph(make_str("Computation of Laplacian eigenvectors commencing",
                    " in FieldSmearingHandler"));
 printLaph(make_str("  number of requested eigenvectors = ",nEigvecs));
 printLaph(make_str("            time extent of lattice = ",nTime));

      // read smeared gauge field 
 StopWatch iotimer; iotimer.start();
 if (!gHandler.querySmearedGaugeField()){
    errorLaph("Unable to get the smeared gauge field: cannot continue");}
 gHandler.copyDataToDevice();
 if (!smeared_gauge_file.empty()){
    printLaph(make_str("\n\nSmeared gauge field obtained from ",smeared_gauge_file,"\n"));}
 
 iotimer.stop();
 iotime+=iotimer.getTimeInSeconds();

         // use the Krylov-spectral restarted Lanczos method (blocked version) to compute
         // the eigenvalues/eigenvectors of minus the 3d Laplacian on all time slices
 bulova.start();
 QudaInvertParam eig_inv_param;
 QudaEigParam eig_param;
 solver_info.setQudaParam(eig_inv_param,eig_param,*qSmearPtr);

   // allocate space for eigenvectors and eigenvalues on the host

 vector<LattField>& laphEigvecs(GB::setLaphEigvecs(*qSmearPtr,*gSmearPtr,*uPtr));
 laphEigvecs.resize(nEigvecs,FieldSiteType::ColorVector);
 vector<complex<double>> laphEigvals(nEigvecs*nTime);
 __complex__ double* h_evals=(__complex__ double*)(laphEigvals.data());
 vector<void*> h_evecs(nEigvecs);
 for (int v=0;v<nEigvecs;++v){
    h_evecs[v]=laphEigvecs[v].getDataPtr();}

    // set starting vector to be a constant one or set to zero for random
 if (solver_info.getStartingVectorType()=="equal_components"){
    complex<double> z(1.0/double(FieldNcolor*LayoutInfo::getLatticeNumSites()),0.0);
    setConstantField(laphEigvecs[0],z);}
 else{
    setZeroField(laphEigvecs[0]);}


   // now determine the eigenvectors!!

 eigensolveQuda(h_evecs.data(), h_evals, &eig_param);

 bulova.stop();
 printLaph(make_strf("\n\n SUCCESS: calculation time = %g seconds\n",
           bulova.getTimeInSeconds()));
 if (solver_info.getChebyshevOrder()>=2){
    printLaph(make_str("  Chebyshev acceleration was used"));}

     //  multiply each eigenvector by a
     //  phase so that the zero-th color component at site (0,0,0)
     //  is real and positive; this uniquely specifies the overall
     //  phase for each eigenvector, which is important since a
     //  change in these phases can change the effective Laph noise.
     //  Using this convention makes the results robust against
     //  eigenvector deletion and subsequent reconstruction.

 bulova.reset(); bulova.start();
 applyLaphPhaseConvention(laphEigvecs);
 bulova.stop();
 printLaph(make_strf(" Phase shift convention applied in %g seconds\n",
           bulova.getTimeInSeconds()));

 if (print_eigvals){
    printLaph("Eigenvalues of -Laplacian:");
    for (int t=0;t<nTime;++t)
    for (int v=0;v<nEigvecs;++v){
       printLaph(make_strf(" eigenvalue[%3d](t=%3d) = %20.15f",v,t,
                 6.0*real(laphEigvals[nEigvecs*t+v])));}} 

//  Do some checks of the results if requested

 if (solver_info.doCheckSolution()){
    printLaph("Performing extra slower checks");
    checkLaphEigvecComputation(laphEigvecs,gHandler.getSmearedGaugeField());}

    // fire up the data handler and output to file(s) if requested

 iotimer.reset();iotimer.start();
if (!smearedQuarkFileStub.empty()) {

    printLaph("Outputting results to file as requested");

    FileListInfo writeFiles(smearedQuarkFileStub+"_level",0,nEigvecs-1);
    DataPutHandlerMF<QuarkSmearingHandler,LevelKey,LevelKey,
          LattField> DHput(*this, writeFiles,
                           "Laph--SmearedQuarkLevelFile",
                           "LaphEigenvectors", true, false);
// ---- lattice geometry (GLOBAL) ----
const std::vector<int>& Nloc  = LayoutInfo::getRankLattExtents();
const std::vector<int>& Npart = LayoutInfo::getCommNumPartitions();

// Convention everywhere in quda_laph: (x,y,z,t)
const int Nx = Nloc[0] * Npart[0];
const int Ny = Nloc[1] * Npart[1];
const int Nz = Nloc[2] * Npart[2];
const int Nt = Nloc[3] * Npart[3];

// color dimension
const int Nc = FieldNcolor;  // = 3
    // ---- HDF5 writer: create ONCE ----
    std::unique_ptr<LaphHDF5Writer> h5writer;
    if (isPrimaryRank()) {
        h5writer.reset(
            new LaphHDF5Writer(
                smearedQuarkFileStub + ".h5",
                Nt, Nz, Ny, Nx, Nc
            )
        );
        // eigenvalues of -Laplacian, as printed above: QUDA's operator is normalised by 1/6
        std::vector<double> evals(size_t(nTime)*nEigvecs);
        for (size_t i = 0; i < evals.size(); ++i)
            evals[i] = 6.0*real(laphEigvals[i]);
        h5writer->write_eigenvalues(evals, nEigvecs);
    }

    // ---- Loop over eigenvectors ----
    for (int k = 0; k < nEigvecs; ++k) {

        // Existing IOMap output
        DHput.open(LevelKey(k));
        DHput.putData(LevelKey(k), laphEigvecs[k]);
        DHput.close();

        // ---- HDF5 output (rank 0 only) ----
	std::vector<std::complex<double>> buffer;
	if (isPrimaryRank()) {
	    buffer.resize(Nt * Nz * Ny * Nx * Nc);
	}

	std::vector<int> coord(4);
	size_t idx = 0;

	for (int t = 0; t < Nt; ++t)
	for (int z = 0; z < Nz; ++z)
	for (int y = 0; y < Ny; ++y)
	for (int x = 0; x < Nx; ++x) {

	    coord[0] = x;
	    coord[1] = y;
	    coord[2] = z;
	    coord[3] = t;

	    // ALL ranks must call this
	    auto site = laphEigvecs[k].getSiteData(coord);

	    // Only rank 0 consumes the data
	    if (isPrimaryRank()) {
		const std::complex<double>* c =
		    reinterpret_cast<const std::complex<double>*>(site.data());

		for (int cidx = 0; cidx < Nc; ++cidx) {
		    buffer[idx++] = c[cidx];
		}
	    }
	}

	// Only rank 0 writes HDF5
	if (isPrimaryRank()) {
	    h5writer->write_level(k, buffer.data());
	}


        printLaph(make_str("Level ", k, " with max ", nEigvecs-1, " done"));
    }
}

// if (!smearedQuarkFileStub.empty()){
//    printLaph("Outputting results to file as requested");
//    FileListInfo writeFiles(smearedQuarkFileStub+"_level",0,nEigvecs-1);
//    DataPutHandlerMF<QuarkSmearingHandler,LevelKey,LevelKey,
//          LattField> DHput(*this,writeFiles,"Laph--SmearedQuarkLevelFile",
//                           "LaphEigenvectors",true,false);
////                          striping_factor,striping_unit);
//    for (int k=0;k<nEigvecs;k++){
//       DHput.open(LevelKey(k)); // open file, write header
//       DHput.putData(LevelKey(k),laphEigvecs[k]);
//       DHput.close();     // finalize current file
//       printLaph(make_str("Level ",k," with max ",nEigvecs-1," done"));} }

 gHandler.clearData();  // clear smeared gauge time slices
 iotimer.stop();
 printLaph(make_strf("Time to write laph eigenvectors = %g seconds",iotimer.getTimeInSeconds()));
 iotime+=iotimer.getTimeInSeconds();
 gHandler.eraseDataOnDevice();
 
   //   THIS IS A HACK:  QUDA LAPH EV SOLVER might be screwing things up so undo
 QudaInfo::clearDeviceGaugeConfiguration();


 printLaph("Computation done \n");

// if (!QudaInfo::gauge_config_on_device){
//    freeGaugeQuda();}   // undoes the hack above in copyDataToDevice

    // Quda's device memory pool wastes a lot of memory if it is loaded
    // with Laplace-mode fields and then used for multigrid solvers.
    // Here we call a Quda internal function to free the pool.
// quda::pool::flush_device();   NEEDED????

 rolex.stop();
 printLaph(make_strf("computeLaphEigenvectors: total time = %g seconds",
           rolex.getTimeInSeconds()));
 printLaph(make_strf("Total file I/O time = %g seconds",iotime));
 printLaph("ran successfully\n");
}



// *************************************************************

    //  This is temporary; should be done on the device

void QuarkSmearingHandler::applyLaphPhaseConvention(vector<LattField>& laph_evecs)
{
 int nev=laph_evecs.size();
 if (nev==0){
    return;}
 for (int v=0;v<nev;++v){
    if (laph_evecs[v].getFieldSiteType()!=FieldSiteType::ColorVector){
       errorLaph("Applying phase convention can only be done to ColorVector fields");}}

 bool dp=(laph_evecs[0].bytesPerWord()==sizeof(std::complex<double>));
 int loc_nsites=LayoutInfo::getRankLatticeNumSites();
 int loc_npsites=loc_nsites/2;
 int start_parity=LayoutInfo::getMyStartParity();
 int nloctime=LayoutInfo::getRankLattExtents()[3];
 int tstride=LayoutInfo::getRankLattExtents()[0]*LayoutInfo::getRankLattExtents()[1]
            *LayoutInfo::getRankLattExtents()[2];
 int incx=FieldNcolor;
 int cbytes=(dp)?sizeof(std::complex<double>):sizeof(std::complex<float>);
 int bps=laph_evecs[0].bytesPerSite();
 complex<double> rephasedp;
 complex<float> rephasesp;

        //  get the rephase factors for each eigvec and local time slice
 vector<char> rephase(nev*nloctime*cbytes);
 if ((LayoutInfo::getMyCommCoords()[0]==0)
   &&(LayoutInfo::getMyCommCoords()[1]==0)
   &&(LayoutInfo::getMyCommCoords()[2]==0)){
    char* rp=rephase.data();
    for (int v=0;v<nev;++v){
       char* fp=reinterpret_cast<char*>(laph_evecs[v].getDataPtr());
       for (int tloc=0;tloc<nloctime;++tloc,rp+=cbytes){
          int parshift=loc_npsites*((start_parity+tloc)%2);
          int start1=((tstride*tloc)/2) + parshift;
          char* x1=fp+bps*start1;         // location of (0,0,0,t)
          if (dp){
             complex<double>* zptr=reinterpret_cast<complex<double>*>(x1);
             complex<double> z(std::conj(*zptr));
             double r=std::abs(z);
             if (r<1e-12){
                errorLaph(make_str("problem applying phase convention: 0-th color component at site",
                          " (0,0,0) has very small magnitude ",r));}  // pray this does not happen!
             rephasedp=z/r;
             std::memcpy(rp,&rephasedp,cbytes);}
          else{
             complex<float>* zptr=reinterpret_cast<complex<float>*>(x1);
             complex<float> z(std::conj(*zptr));
             float r=std::abs(z);
             if (r<1e-8){
                errorLaph(make_str("problem applying phase convention: 0-th color component at site",
                          " (0,0,0) has very small magnitude ",r));}  // pray this does not happen!
             rephasesp=z/r;
             std::memcpy(rp,&rephasesp,cbytes);}}}}

#ifdef ARCH_PARALLEL
    // now broadcast these rephase factors to the ranks that need them
 vector<int> comm_coords(LayoutInfo::Ndim);
 comm_coords[LayoutInfo::Ndim-1]=LayoutInfo::getMyCommCoords()[LayoutInfo::Ndim-1];
 comm_coords[0]=0; comm_coords[1]=0; comm_coords[2]=0;
 int orig_sender_rank=LayoutInfo::getRankFromCommCoords(comm_coords);
 int sender_rank=0;
 vector<int> broadcast_ranks;
 int count=0;
 for (comm_coords[0]=0;comm_coords[0]<LayoutInfo::getCommNumPartitions()[0];++comm_coords[0])
 for (comm_coords[1]=0;comm_coords[1]<LayoutInfo::getCommNumPartitions()[1];++comm_coords[1])
 for (comm_coords[2]=0;comm_coords[2]<LayoutInfo::getCommNumPartitions()[2];++comm_coords[2],++count){
    int next_rank=LayoutInfo::getRankFromCommCoords(comm_coords);
    if (next_rank==orig_sender_rank){
       sender_rank=count;}
    broadcast_ranks.push_back(next_rank);}
 if (broadcast_ranks.size()>1){
    if (int(broadcast_ranks.size())==LayoutInfo::getNumRanks()){
       comm_broadcast(rephase.data(),nev*nloctime*cbytes,orig_sender_rank);}
    else{
       MPI_Group world_group;
       MPI_Comm_group(MPI_COMM_WORLD, &world_group);
       MPI_Group time_group;
       MPI_Group_incl(world_group, broadcast_ranks.size(), broadcast_ranks.data(), &time_group);
       MPI_Comm time_comm;
       MPI_Comm_create_group(MPI_COMM_WORLD, time_group, sender_rank, &time_comm);
       if (time_comm != MPI_COMM_NULL){
          int status=MPI_Bcast(rephase.data(), nev*nloctime*cbytes, MPI_BYTE, sender_rank, time_comm);
          if (status!=MPI_SUCCESS){
             errorLaph("Broadcast of re-phase factor in applyLaphPhaseConvention failed");}}
       MPI_Group_free(&time_group);
       MPI_Group_free(&world_group);
       MPI_Comm_free(&time_comm);}}
#endif

    // now apply the rephase factors
 const char* rf=rephase.data();
 for (int v=0;v<nev;++v){
    char* fp=reinterpret_cast<char*>(laph_evecs[v].getDataPtr());
    for (int tloc=0;tloc<nloctime;++tloc,rf+=cbytes){
       int parshift=loc_npsites*((start_parity+tloc)%2);
       int start1=((tstride*tloc)/2) + parshift;
       int stop1=((1+tstride*(tloc+1))/2) + parshift;
       int n1=stop1-start1;
       parshift=loc_npsites*((start_parity+1+tloc)%2);
       int start2=((1+tstride*tloc)/2) + parshift;
       int stop2=((tstride*(tloc+1))/2) + parshift;
       int n2=stop2-start2;
       char* x1=fp+bps*start1;         // location of (0,0,0,t)
       char* x2=fp+bps*start2;         // location of (1,0,0,t)
       for (int c=0;c<FieldNcolor;++c){
          if (dp){
             cblas_zscal(n1,rf,x1,incx);
             cblas_zscal(n2,rf,x2,incx);}
          else{
             cblas_cscal(n1,rf,x1,incx);
             cblas_cscal(n2,rf,x2,incx);}
          x1+=cbytes; x2+=cbytes;}
       }}
#ifdef ARCH_PARALLEL
 comm_barrier();
#endif
}

// **********************************************************************************

   // This is slow CPU code.  Use it only for debugging purposes, or as a one-time
   // run to ensure correct results, then do not use for subsequent runs.

void QuarkSmearingHandler::checkLaphEigvecComputation(const vector<LattField>& laphEigvecs,
                                                      const vector<LattField>& smeared_gauge_field)
{
 int nTime = uPtr->getTimeExtent();
 int nEigvecs = qSmearPtr->getNumberOfLaplacianEigenvectors();
 Array<double> block_eigvals(nEigvecs,nTime); 
 vector<double> offmaxmag(nTime,0.0);
 LattField minus_delta_on_ev(FieldSiteType::ColorVector);
 for (int v=0;v<nEigvecs;++v){
       // act with the spatial Laplacian on this eigenvector  M=-Delta  M x = lambda x
    applyMinusSpatialLaplacian(minus_delta_on_ev,laphEigvecs[v],smeared_gauge_field);
    vector<complex<double>> eigvals(getTimeSlicedInnerProducts(laphEigvecs[v],minus_delta_on_ev));
    vector<complex<double>> norm(getTimeSlicedInnerProducts(laphEigvecs[v],laphEigvecs[v]));
    for (int t=0;t<nTime;++t){
    //   printLaph(make_strf(" eigval[%d] (t=%d) is (%20.15f, %20.15f)",v,t,real(eigvals[t]),imag(eigvals[t])));
    //   printLaph(make_strf(" norm[%d] (t=%d) is (%20.15f, %20.15f)",v,t,real(norm[t]),imag(norm[t])));
       block_eigvals(v,t)=real(eigvals[t])/real(norm[t]);}
    for (int vv=0;vv<nEigvecs;++vv){
       if (vv!=v){
          vector<complex<double>> offdiag(getTimeSlicedInnerProducts(laphEigvecs[vv],minus_delta_on_ev));
          for (int t=0;t<nTime;++t){
             double offdiagmag=std::abs(offdiag[t]);
             if (offdiagmag>offmaxmag[t]){
                offmaxmag[t]=offdiagmag;}}}}}
 for (int t=0;t<nTime;++t){
    printLaph(make_str("\nCheck of Laph eigenvectors for time = ",t));
    printLaph(make_strf("  Maximum magnitude of offdiagonal <eigvec[v] | -Delta | eigvec[vv]> = %g",
              offmaxmag[t]));
    for (int v=0;v<nEigvecs;++v){
       bool orderok=(v==0)||(block_eigvals(v,t)>=block_eigvals(v-1,t));
       string ok=(orderok)?"":" Wrong order";
       printLaph(make_strf("   Eigenvalue[%3d] = %20.15f %s",v,block_eigvals(v,t),ok));}}
}


// *************************************************************

     // if eigenvectors are in the HostGlobal, returns a reference to them;
     // if not, reads the eigenvectors from file(s) and places them in
     // the HostGlobal

const std::vector<LattField>& QuarkSmearingHandler::getLaphEigenvectors()
{
 if (!GB::theLaphEigvecsAreSet(*qSmearPtr,*gSmearPtr,*uPtr)){
    if (!loadLaphEigenvectors()){
       errorLaph("Was unable to get the Laph Eigenvectors");}}
 return GB::getLaphEigvecs(*qSmearPtr,*gSmearPtr,*uPtr);
}


bool QuarkSmearingHandler::queryLaphEigenvectors()
{
 if (!GB::theLaphEigvecsAreSet(*qSmearPtr,*gSmearPtr,*uPtr)){
    return loadLaphEigenvectors();}
 return true;
}


bool QuarkSmearingHandler::loadLaphEigenvectors()
{
 check_info_set("getLaphEigenvector",1);
 if (!m_read_mode) return false;
 uint nlevels=qSmearPtr->getNumberOfLaplacianEigenvectors();
 vector<LattField>& theLaphEigvecs(GB::setLaphEigvecs(*qSmearPtr,*gSmearPtr,*uPtr));
 if (theLaphEigvecs.size()>=nlevels) return true;  // already in HostGlobal
 if (smearedQuarkFileStub.empty()) return false;

 if (!fileExists(smearedQuarkFileStub+"_level.0")){
    string h5path;
    if (fileExists(smearedQuarkFileStub+"_symcorr.h5"))
       h5path = smearedQuarkFileStub+"_symcorr.h5";
    else if (fileExists(smearedQuarkFileStub+".h5"))
       h5path = smearedQuarkFileStub+".h5";
    else if (fileExists(smearedQuarkFileStub))
       h5path = smearedQuarkFileStub;
    if (!h5path.empty()){
       printLaph(make_str("Reading LapH eigenvectors from HDF5 file: ", h5path));
       const std::vector<int>& Nloc  = LayoutInfo::getRankLattExtents();
       const std::vector<int>& Npart = LayoutInfo::getCommNumPartitions();
       const int Nx = Nloc[0] * Npart[0];
       const int Ny = Nloc[1] * Npart[1];
       const int Nz = Nloc[2] * Npart[2];
       const int Nt = Nloc[3] * Npart[3];
       const int Nc = FieldNcolor;
       theLaphEigvecs.resize(nlevels);
       for (uint k=0; k<nlevels; ++k)
          theLaphEigvecs[k].reset(FieldSiteType::ColorVector);

       hid_t h5f = H5Fopen(h5path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
       if (h5f < 0) {
          printLaph("unable to open HDF5 eigenvector file");
          return false;
       }
       hid_t ctype = H5Tcreate(H5T_COMPOUND, sizeof(std::complex<double>));
       H5Tinsert(ctype, "r", 0, H5T_NATIVE_DOUBLE);
       H5Tinsert(ctype, "i", sizeof(double), H5T_NATIVE_DOUBLE);

       if (H5Lexists(h5f, "/eigenvectors/level_0", H5P_DEFAULT) > 0) {
          std::vector<std::complex<double>> buf(size_t(Nt)*Nz*Ny*Nx*Nc);
          std::vector<int> coord(4);
          for (uint k=0; k<nlevels; ++k) {
             std::string dname = "/eigenvectors/level_" + make_string(k);
             hid_t dset = H5Dopen2(h5f, dname.c_str(), H5P_DEFAULT);
             if (dset < 0) { H5Tclose(ctype); H5Fclose(h5f); return false; }
             H5Dread(dset, ctype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
             H5Dclose(dset);
             size_t idx = 0;
             for (int t=0; t<Nt; ++t)
             for (int z=0; z<Nz; ++z)
             for (int y=0; y<Ny; ++y)
             for (int x=0; x<Nx; ++x) {
                coord[0]=x; coord[1]=y; coord[2]=z; coord[3]=t;
                int recv_rank, rank_site_idx;
                LayoutInfo::getCommInfoFromLatticeCoords(coord, recv_rank, rank_site_idx);
                if (recv_rank == LayoutInfo::getMyRank()) {
                   std::complex<double>* dst = reinterpret_cast<std::complex<double>*>(theLaphEigvecs[k].getDataPtr()) + Nc * rank_site_idx;
                   for (int c=0; c<Nc; ++c) dst[c] = buf[idx + c];
                }
                idx += Nc;
             }
          }
       } else {
          hid_t dset = H5Dopen2(h5f, "/eigenvectors", H5P_DEFAULT);
          if (dset < 0) { H5Tclose(ctype); H5Fclose(h5f); return false; }
          hid_t fspace = H5Dget_space(dset);
          hsize_t dims[6] = {0,0,0,0,0,0};
          H5Sget_simple_extent_dims(fspace, dims, nullptr);
          const size_t nmodes_file = dims[5];
          if (nmodes_file < nlevels) {
             H5Sclose(fspace); H5Dclose(dset); H5Tclose(ctype); H5Fclose(h5f);
             return false;
          }
          hsize_t mdims[5] = { static_cast<hsize_t>(Nz), static_cast<hsize_t>(Ny), static_cast<hsize_t>(Nx), static_cast<hsize_t>(Nc), static_cast<hsize_t>(nmodes_file) };
          hid_t mspace = H5Screate_simple(5, mdims, nullptr);
          std::vector<std::complex<double>> tbuf(size_t(Nz)*Ny*Nx*Nc*nmodes_file);
          std::vector<int> coord(4);
          for (int t=0; t<Nt; ++t) {
             hsize_t start[6] = { static_cast<hsize_t>(t), 0, 0, 0, 0, 0 };
             hsize_t count[6] = { 1, static_cast<hsize_t>(Nz), static_cast<hsize_t>(Ny), static_cast<hsize_t>(Nx), static_cast<hsize_t>(Nc), static_cast<hsize_t>(nmodes_file) };
             H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
             H5Dread(dset, ctype, mspace, fspace, H5P_DEFAULT, tbuf.data());
             for (int z=0; z<Nz; ++z)
             for (int y=0; y<Ny; ++y)
             for (int x=0; x<Nx; ++x) {
                coord[0]=x; coord[1]=y; coord[2]=z; coord[3]=t;
                int recv_rank, rank_site_idx;
                LayoutInfo::getCommInfoFromLatticeCoords(coord, recv_rank, rank_site_idx);
                if (recv_rank == LayoutInfo::getMyRank()) {
                   const size_t base = ((size_t(z)*Ny + y)*Nx + x)*Nc*nmodes_file;
                   for (uint k=0; k<nlevels; ++k) {
                      std::complex<double>* dst = reinterpret_cast<std::complex<double>*>(theLaphEigvecs[k].getDataPtr()) + Nc * rank_site_idx;
                      for (int c=0; c<Nc; ++c)
                         dst[c] = tbuf[base + c*nmodes_file + k];
                   }
                }
             }
          }
          H5Sclose(mspace);
          H5Sclose(fspace);
          H5Dclose(dset);
       }
       H5Tclose(ctype);
       H5Fclose(h5f);
       printLaph(make_strf("Successfully loaded %d LapH eigenvectors from HDF5", nlevels));
       return true;
    }
 }

        // read from file(s)
 FileListInfo files(smearedQuarkFileStub+"_level",0,nlevels-1,false);
 try{ 
    theLaphEigvecs.resize(nlevels);
    DataGetHandlerMF<QuarkSmearingHandler,LevelKey,LevelKey,LattField> DH(*this,
              files,"Laph--SmearedQuarkLevelFile","LaphEigenvectors");
    for (uint eigpair_num=0;eigpair_num<nlevels;++eigpair_num){
       LevelKey key(eigpair_num);
       theLaphEigvecs[eigpair_num]=DH.getData(key,key);  // does a copy
       printLaph(make_strf("read LapH eigvec level %d",eigpair_num));
       DH.removeData(key,key);}}
 catch(const std::exception& xp){
   printLaph("unable to read Laph eigenvectors from file(s)");
   return false;}
 return true;
}


void QuarkSmearingHandler::writeHeader(XMLHandler& xmlw, const LevelKey& fkey, 
                                       int suffix)
{
 if (suffix!=fkey.value){
    errorLaph("level suffix does not match file key");}
 xmlw.set_root("LaphEigenvectors");
 XMLHandler xmltmp;
 gSmearPtr->output(xmltmp); xmlw.put_child(xmltmp);
 uPtr->output(xmltmp); xmlw.put_child(xmltmp);
 qSmearPtr->output(xmltmp); xmlw.put_child(xmltmp);
 fkey.output(xmltmp); xmlw.put_child(xmltmp);
}

bool QuarkSmearingHandler::checkHeader(XMLHandler& xml_in, int suffix)
{
 if (xml_tag_count(xml_in,"LaphEigenvectors")!=1) return false;
 XMLHandler xmlr(xml_in,"LaphEigenvectors");
 try {
    //GaugeConfigurationInfo gauge_check(xmlr);   //  TO MATCH USQCD CHANGE LATER!!
    //uPtr->checkEqual(gauge_check);
    GluonSmearingInfo gsmear_check(xmlr);
    gSmearPtr->checkEqual(gsmear_check);
    QuarkSmearingInfo qsmear_check(xmlr);
    if (m_read_mode){
       qSmearPtr->checkEqual(qsmear_check);
       LevelKey level_check(xmlr);
       if (level_check.value!=suffix){throw(std::invalid_argument("error"));}}
  //  else{
  //     qSmearPtr->checkEqual(qsmear_check);
  //     TimeKey time_check(xmlr);
  //     if (time_check.value!=suffix){throw(std::invalid_argument("error"));}
  //     multi1d<double> eigvals;
  //     read(xmlr,"Eigenvalues",eigvals);
  //     for (int iL=0; iL<eigvals.size(); ++iL)
  //        Eigenvalues[iL][suffix-uPtr->getMinTime()]=eigvals[iL];}
    }
 catch(const std::exception& xp) { return false;}
 return true;
}

// ******************************************************************
}
