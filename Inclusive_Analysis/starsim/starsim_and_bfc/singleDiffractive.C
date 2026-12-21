// macro to instantiate the Geant3 from within
// STAR  C++  framework and get the starsim prompt
// To use it do
//  root4star starsim.C

class St_geant_Maker;
St_geant_Maker* geant_maker = 0;

class StarGenEvent;
StarGenEvent* event = 0;

class StarPrimaryMaker;
StarPrimaryMaker* _primary = 0;

class StarFilterMaker;
StarFilterMaker* filter = 0;

std::map<int, int> date;
std::map<int, int> time;

// ----------------------------------------------------------------------------
bool loadTimestampFile(){
    ifstream fp;
    fp.open("./StRoot/run17_date_time.txt");
    if(!fp.is_open()){
        printf("Run timestamp file could not be loaded\n");
        return false;
    }
    int runNumb;
    int DateSt;
    int timeSt;
    int rowNumber = 0;
    while(fp.good()){
        std::string line;
        fp>>DateSt>>timeSt>>runNumb;
        date[runNumb] = DateSt;
        time[runNumb] = timeSt;
        rowNumber++;
    }
    printf("Imported %d rows\n", rowNumber);

    return true;
}
// ----------------------------------------------------------------------------
bool getBeamlineParameters(int runNumber, double* beamline){
    loadTimestampFile();
    //checking if run actually exists on a list
    if(date.find(runNumber)==date.end()||time.find(runNumber)==time.end()){
        printf("Run does not exist in the list, possibly it isn't from Run17?\n");
        return false;
    }
    //database maker setup
    printf("Database setup start; run %d\n", runNumber);
    St_db_Maker* dbMk = new St_db_Maker("dbMaker", "MySQL:StarDb", "$STAR/StarDb");
    dbMk->SetDebug();
    int dt = date.find(runNumber)->second;
    int tt = time.find(runNumber)->second;
    dbMk->SetDateTime(dt, tt);
    dbMk->SetFlavor("ofl");
    dbMk->Init();
    dbMk->Make();
    printf("Database setup finished\n");

    TDataSet* DB = 0;
    DB = dbMk->GetDataBase("Calibrations/rhic/vertexSeed");
    if(!DB){
        printf("ERROR: no table found in db, or malformed local db config\n");
        return false;
    }

    St_vertexSeed* dataset = 0;
    dataset = (St_vertexSeed*)DB->Find("vertexSeed");
    Int_t rows = dataset->GetNRows();
    if(rows>1)
        printf("INFO: found INDEXED table with "<<rows<<" rows\n");

    if(dataset){
        vertexSeed_st* table = dataset->GetTable();
        beamline[0] = table->x0;
        beamline[1] = table->y0;
        beamline[2] = table->dxdz;
        beamline[3] = table->dydz;
    } else{
        printf("ERROR: dataset does not contain requested table\n");
        return false;
    }

    printf("Database set up successfully\n");
    return true;
}
// ----------------------------------------------------------------------------
void geometry(TString tag, Bool_t agml = true){
    TString cmd = "DETP GEOM "; cmd += tag;
    if(!geant_maker) geant_maker = (St_geant_Maker*)chain->GetMaker("geant");
    geant_maker->LoadGeometry(cmd);
    //  if ( agml ) command("gexec $STAR_LIB/libxgeometry.so");
}
// ----------------------------------------------------------------------------
void command(TString cmd){
    if(!geant_maker) geant_maker = (St_geant_Maker*)chain->GetMaker("geant");
    geant_maker->Do(cmd);
}
// ----------------------------------------------------------------------------
// trig()  -- generates one event
// trig(n) -- generates n+1 events.
//
// NOTE:  last event generated will be corrupt in the FZD file
//
void trig(Int_t n = 1){
    chain->EventLoop(n);
    _primary->event()->Print();
}
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
void Pythia8(std::string filter_name){
    // Create the pythia 8 event generator and add it to 
    // the primary generator
    StarPythia8* pythia8 = new StarPythia8("pythia8");

    //general beam options
    pythia8->SetFrame("CMS", 510.0);
    pythia8->SetBlue("proton");
    pythia8->SetYell("proton");

    //collision options
    pythia8->Set("SoftQCD:singleDiffractive = on");
    pythia8->Set("SigmaTotal:zeroAXB = off");

    // reggeon sample - uncomment both lines below to apply pion structure
    // pythia8->Set("PDF:PomSet = 2");
    // pythia8->Set("PDF:piSet = 2");

    //production/decay options

    //in Init() K0S and Lambda decays are turned off, which allows Geant to simulate them
    //turning them on after Init() (so that it would work actually) would remove them from Geant simulation pool
    //and they would not be present in MuDst files
    //Turning off K*(892) and phi(1020) decays doesn't work, beacuse their simulation is not implemented in Geant

    // 0 if a channel is off,
    // 1 if on,
    // 2 if on for a particle but off for an antiparticle,
    // 3 if on for an antiparticle but off for a particle.

    if(filter_name=="K0S"){
        //nothing - decay of K0S is handled by Geant due to their long life length

        //setting only charged decay products
        // //K0S
        // pythia8->Set("310:onMode=0");
        // pythia8->Set("310:OnIfMatch=211 -211");
        // pythia8->Set("-310:onMode=0");
        // pythia8->Set("-310:OnIfMatch=-211 211");
    } else if(filter_name=="Lambda0"){
        //nothing - decay of Lambda0 is handled by Geant due to their long life length

        //setting only charged decay products
        // //Lambda0
        // pythia8->Set("3122:onMode=0");
        // pythia8->Set("3122:OnIfMatch=2212 -211");
        // pythia8->Set("-3122:onMode=0");
        // pythia8->Set("-3122:OnIfMatch=-2212 211");
    } else if(filter_name=="Kstar"){
        //setting only charged decay products
        //K*(892)
        pythia8->Set("313:onMode=0");
        pythia8->Set("313:OnIfMatch=321 -211");
        pythia8->Set("-313:onMode=0");
        pythia8->Set("-313:OnIfMatch=-321 211");
    } else if(filter_name=="phi"){
        //setting only charged decay products
        //phi
        pythia8->Set("333:onMode=0");
        pythia8->Set("333:OnIfMatch=321 -321");
        pythia8->Set("-333:onMode=0");
        pythia8->Set("-333:OnIfMatch=-321 321");
    } else if(filter_name=="strange"){
        //setting only charged decay products
        //(not for K0S and Lambda0 - it still does not make sense to do that)
        //K*(892)
        pythia8->Set("313:onMode=0");
        pythia8->Set("313:OnIfMatch=321 -211");
        pythia8->Set("-313:onMode=0");
        pythia8->Set("-313:OnIfMatch=-321 211");
        //phi
        pythia8->Set("333:onMode=0");
        pythia8->Set("333:OnIfMatch=321 -321");
        pythia8->Set("-333:onMode=0");
        pythia8->Set("-333:OnIfMatch=-321 321");
    } else if(filter_name=="general"){
        //nothing, this is the default setting
    } else{
        printf("Something went wrong with filter choice\n");
        return 1;
    }

    _primary->AddGenerator(pythia8);
}
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
void singleDiffractive(Int_t nevents = 10, std::string filter_name, Int_t runNumber = 18091010, Int_t rngSeed = 1234){
    gROOT->ProcessLine(".L bfc.C");
    {
        TString simple = "y2017a geant gstar usexgeom agml";
        bfc(0, simple);
    }

    gSystem->Load("libVMC.so");
    gSystem->Load("StarGeneratorUtil.so");
    gSystem->Load("StarGeneratorEvent.so");
    gSystem->Load("StarGeneratorBase.so");
    gSystem->Load(".$STAR_HOST_SYS/lib/StarGeneratorFilt.so");
    gSystem->Load("Pythia8_3_03.so");
    gSystem->Load("libMathMore.so");

    // Force loading of xgeometry
    gSystem->Load("xgeometry.so");

    // Setup RNG seed and map all ROOT TRandom here
    StarRandom::seed(rngSeed);
    StarRandom::capture();

    // Create the primary event generator and insert it
    // before the geant maker
    _primary = new StarPrimaryMaker();
    _primary->SetFileName("results/singleDiffractive.root");
    chain->AddBefore("geant", _primary);

    //addig filter to primary event maker
    //TODO: make those filters work, cause currently only SingleDiffractiveGeneralHadronFilter works
    if(filter_name=="K0S"){
        filter = new ParticleK0SFilter();
    } else if(filter_name=="Lambda0"){
        filter = new ParticleLambda0Filter();
    } else if(filter_name=="Kstar"){
        filter = new ParticleKstarFilter();
    } else if(filter_name=="phi"){
        filter = new ParticlePhiFilter();
    } else if(filter_name=="strange"){
        filter = new StrangeHadronFilter();
    } else if(filter_name=="general"){
        filter = new SingleDiffractiveGeneralHadronFilter();
    } else{
        printf("Something went wrong with filter choice\n");
        return 1;
    }
    //setting its privilege
    filter->SetAttr(".Privilege", 1);
    _primary->AddFilter(filter);
    //not needed, set to 1 if you want to keep all despite filter working
    _primary->SetAttr("FilterKeepAll", int(0));
    //not needed, set to 1 if you want 1000 tries instead of 1000 events generated
    _primary->SetAttr("FilterSkipRejects", int(0));
    //ACTUALLY NEEDED, set to 1 if you want to keep rejected events
    _primary->SetAttr("FilterKeepHeader", int(0));
    //needed for ability to skip events
    _primary->SetAttr(".Privilege", 1);

    Pythia8(filter_name);

    // Setup cuts on which particles get passed to geant for
    //   simulation.  (To run generator in standalone mode,
    //   set ptmin=1.0E9.)
    // turned off eta cuts to save diffractive protons
    _primary->SetPtRange(0.0, -1.0);         // GeV
    _primary->SetEtaRange(1.0, -1.0);
    _primary->SetPhiRange(0., TMath::TwoPi());

    // Setup a realistic vertex distribution:
    //z parameter fit from data
    //TODO: actually change it to a reasonable value
    _primary->SetSigma(0.015, 0.015, 50.);

    //settings taken from the database for the run given
    //default run 18091010
    //RTS Start Time 2017-04-01 08:36:11 GMT
    //TODO: change it to just get those values from the timestamp (there is a function for that)
    double beamline[4] = { 0,0,0,0 };
    if(runNumber==0)
        runNumber = 18091010;
    getBeamlineParameters(runNumber, beamline);
    printf("Beamline parameters:\nx0:\t%lf\ny0:\t%lf\ndxdz:\t%lf\ndydz:\t%lf\n", beamline[0], beamline[1], beamline[2], beamline[3]);
    _primary->SetVertex(beamline[0], beamline[1], 0.);
    _primary->SetSlope(beamline[2], beamline[3]);

    _primary->Init();

    // Setup geometry
    geometry("y2017a field=-5.0");
    command("gkine -4 0");

    //output file
    command("gfile o results/singleDiffractive.fzd");

    trig(nevents);

    chain->Finish();

    command("call agexit");  // Make sure that STARSIM exits properly

}
