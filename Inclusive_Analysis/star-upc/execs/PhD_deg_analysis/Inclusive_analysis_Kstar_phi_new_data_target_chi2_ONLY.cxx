//cpp headers
#include <map>
#include <fstream>
#include <deque>
#include <unordered_map>

//ROOT headers
#include <ROOT/TThreadedObject.hxx>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <ROOT/TTreeProcessorMT.hxx>
#include <TRandom3.h>
#include <TFileCollection.h>
#include <THashList.h>
#include <TFileInfo.h>
#include <TSystem.h>
#include <THnSparse.h>
#include <THStack.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TIterator.h>

// picoDst headers
#include "StRPEvent.h"
#include "StUPCRpsTrack.h"
#include "StUPCRpsTrackPoint.h"
#include "StUPCEvent.h"
#include "StUPCTrack.h"
#include "StUPCBemcCluster.h"
#include "StUPCVertex.h"
#include "StUPCTofHit.h"
#include "StPicoPhysicalHelix.h"
#include "StEfficiencyCorrector3D.h"

//my headers
#include "UsefulThings.h"
#include "ProcessingInsideLoop.h"
#include "ProcessingOutsideLoop.h"

enum{
    kAll = 1, kCPT, kRP, kOneVertex, kTPCTOF,
    kTotQ, kMax
};
enum SIDE{ E = 0, East = 0, W = 1, West = 1, nSides };
enum PARTICLES{ Pion = 0, Kaon = 1, Proton = 2, nParticles };
const double particleMass[nParticles] = { 0.13957, 0.493677, 0.93827 }; // pion, kaon, proton in GeV /c^2 
enum BRANCH_ID{ EU, ED, WU, WD, nBranches };
enum RP_ID{ E1U, E1D, E2U, E2D, W1U, W1D, W2U, W2D, nRomanPots };
enum SUSPECTED_PARTICLES{ K0S, Lambda, Kstar, Phi };
string particleNicks[EXTENDED_PARTICLES::nParticlesExtended] = { "e", "pi", "K", "p" };
enum DATA_TYPE{ data, starsim, embedding };

struct pairInfo{
    //track numbers in event (because of the way TTree works, their memory address might be duplicated)
    int trackIndex1, trackIndex2;

    //values characteristic for every pair
    double chi2, mass, efficiency;

    //kinematic variables to plot by
    double pT, eta;
};
pairInfo make_pairInfo(int trackIndex1, int trackIndex2, double chi2, double mass, double efficiency, double pT, double eta){
    pairInfo temp;
    temp.trackIndex1 = trackIndex1;
    temp.trackIndex2 = trackIndex2;
    temp.chi2 = chi2;
    temp.mass = mass;
    temp.efficiency = efficiency;
    temp.pT = pT;
    temp.eta = eta;
    return temp;
}

enum CHARGE{ positive = 0, negative = 1, nCharge = 2 };
TFile* getNewestFile(std::string folder, std::string filename);
StEfficiencyCorrector3D* getInitialisedEfficiencyCorrector(std::string folder, CHARGE charge, PARTICLES particle);
std::pair<PARTICLES, PARTICLES> getPairPID(std::string pair_with_underscore);
StEfficiencyCorrector3D::ParticleType enumPIDTranslator(PARTICLES pid);
std::string reversePair(std::string pair_with_underscore);
std::string reversePairAndRemoveUnderscore(std::string pair_with_underscore);
bool limitsForParticles(std::string pair_with_underscore, StUPCTrack* track1, StUPCTrack* track2);
TParticle* getMother(StUPCEvent* inputUPCpointer, TParticle* particle1, TParticle* particle2);

int main(int argc, char** argv){

    //argv:
    //1 - .root file or .list list
    //2 - output folder
    //3 - (optional) number of cores
    //4 - (optional) number of events to look back for (default 1 to speed things up, 1000 gives good results for mixed background)
    //5 - (optional) folder with efficiency files for Sneha's efficiency correction (named SPPion*.root/SPProton*.root/SPKaon*.root)

    int nthreads = 1;
    int total_events_in_queue = 1000;
    std::string efficiency_folder = "";
    switch(argc){
    case 6:
        nthreads = atoi(argv[3]);
        total_events_in_queue = atoi(argv[4]);
        efficiency_folder = argv[5];
        break;
    case 5:
        //if the last one is a path, then we have # of cores & path to efficiency corrections
        //if both are numbers, we have # of cores & number of previous events
        if(atoi(argv[4])==0){
            nthreads = atoi(argv[3]);
            efficiency_folder = argv[4];
        } else{
            nthreads = atoi(argv[3]);
            total_events_in_queue = atoi(argv[4]);
        }
        break;
    case 4:
        //if it is the path, then we have path to efficiency corrections
        //if it is the number, we have number of cores
        if(atoi(argv[3])==0){
            efficiency_folder = argv[3];
        } else{
            nthreads = atoi(argv[3]);
        }
        break;
    default:
        printf("Invalid number of arguments. Proper argument usage:\n");
        printf("argv[1] - .root file or .list list\n");
        printf("argv[2] - output folder\n");
        printf("argv[3] - (optional) number of cores (default 1)\n");
        printf("argv[4] - (optional) number of events to look back for (default 1000 - gives good results for mixed background)\n");
        printf("argv[5] - (optional) folder for Sneha's efficiency correction files(named SPPion*.root/SPProton*.root/SPKaon*.root)\n");
        return 1;
        break;
    }
    //summary
    printf("Program is running on %d threads\n", nthreads);
    printf("Previous events to combine for mixed background: %d\n", total_events_in_queue);
    printf("Efficiency corrections folder: %s\n", efficiency_folder.length()!=0 ? efficiency_folder.c_str() : "Not used");
    //because number of events includes the current one, we need to add 1
    total_events_in_queue++;

    ROOT::EnableThreadSafety();
    //actually i'm not sure if it's needed here
    ROOT::EnableImplicitMT(nthreads); //turn on multicore processing

    //preparing input & output
    TChain* upcChain = new TChain("mUPCTree");
    if(ConnectInput(argc, argv, upcChain)){
        cout<<"All files connected"<<endl;
    }
    const string& outputFolder = argv[2];

    //checking what kind of data we are reading (by checking just 1st event, and hopefully noone mixes them up)
    //TODO: make it recognize the mix-up
    //TODO: make it recognise DATA_TYPE::embedding, although idk on what grounds yet
    DATA_TYPE data_type = DATA_TYPE::data;
    StUPCEvent* evt = nullptr;
    upcChain->SetBranchAddress("mUPCEvent", &evt);
    upcChain->GetEntry(0);
    if(evt&&evt->getNumberOfMCParticles()>0){
        data_type = DATA_TYPE::starsim;
    }
    upcChain->ResetBranchAddresses();
    switch(data_type){
    default:
    case DATA_TYPE::data:
        printf("Detected detector data\n");
        break;
    case DATA_TYPE::starsim:
        printf("Detected starsim data\n");
        break;
    case DATA_TYPE::embedding:
        printf("Detected embedding data\n");
        printf("NOT YET IMPLEMENTED!!!\n");
        return 1;
        break;
    }

    //adding chi2 histograms
    //file with sigma values:
    ifstream sigmaFile;
    string line;
    char sigmaName[10];
    double sigmaValue;
    map<string, double> sigmaMap;
    sigmaFile.open("STAR-Analysis/Inclusive_Analysis/star-upc/AnaOutput_Inclusive_analysis_Kstar_phi_new_data_TOF_tests_sigmaValues.txt");
    while(getline(sigmaFile, line)){
        sscanf(line.c_str(), "%s\t\t%lf", sigmaName, &sigmaValue);
        sigmaMap.insert({ string(sigmaName), sigmaValue });
    }
    sigmaFile.close();

    //pairs that are actively looked for
    std::vector<std::string> shortenedPairTab = { "Kpi", "piK", "KK" };
    std::vector<std::string> pairTabWithUnderscores = { "K_pi", "pi_K", "p_pi", "pi_p", "K_K", "pi_pi", "p_p" };
    std::vector<std::string> pairTab;
    std::vector<std::pair<PARTICLES, PARTICLES>> pairTabPID;
    for(auto&& temp_pair:pairTabWithUnderscores){
        std::string temp_pair_copy = temp_pair;
        temp_pair_copy.erase(std::remove(temp_pair_copy.begin(), temp_pair_copy.end(), '_'), temp_pair_copy.end());
        pairTab.push_back(temp_pair_copy);
        pairTabPID.push_back(getPairPID(temp_pair));
    }

    //setting up efficiency correction
    StEfficiencyCorrector3D* totalEfficiencyCorrector[nCharge][nParticles];
    bool loadedCorrectorCorrectly = true;
    for(size_t i = 0; i<nCharge; i++){
        for(size_t j = 0; j<nParticles; j++){
            totalEfficiencyCorrector[i][j] = getInitialisedEfficiencyCorrector(efficiency_folder, static_cast<CHARGE>(i), static_cast<PARTICLES>(j));
            if(totalEfficiencyCorrector[i][j]==nullptr){
                loadedCorrectorCorrectly = false;
                break;
            }
        }
        if(!loadedCorrectorCorrectly)
            break;
    }
    printf("Corrections initialised %s\n", loadedCorrectorCorrectly ? "successfully!" : "unsuccessfully! Falling back to default weight of 1.");
    //a nice wrapper
    auto efficiency_coefficient = [&](int total_pair_charge, std::string pairNameWithUnderscore, StUPCTrack* positive_track, StUPCTrack* negative_track, double Vz_positive, double Vz_negative){
        //fallback if something broke
        if(!loadedCorrectorCorrectly)
            return 1.;
        //if success, we gotta load all the variables
        double pt1 = positive_track->getPt();
        double pt2 = negative_track->getPt();
        double eta1 = positive_track->getEta();
        double eta2 = negative_track->getEta();

        //choosing correct ID for detected tracks
        std::pair<PARTICLES, PARTICLES> id_both = getPairPID(pairNameWithUnderscore);

        //calculating correction
        double efficiency = 1.;
        //positive
        efficiency *= totalEfficiencyCorrector[total_pair_charge>=0 ? positive : negative][id_both.first]->getCombinedEfficiency(eta1, pt1, Vz_positive, total_pair_charge>=0 ? 1 : -1, enumPIDTranslator(id_both.first));
        //negative
        efficiency *= totalEfficiencyCorrector[total_pair_charge<=0 ? negative : positive][id_both.second]->getCombinedEfficiency(eta2, pt2, Vz_negative, total_pair_charge<=0 ? -1 : 1, enumPIDTranslator(id_both.second));

        return efficiency;
    };

    //histograms
    ProcessingOutsideLoop outsideprocessing;
    //diagnostic histograms
    outsideprocessing.AddHistogram(TH1D("pairInfoSignal", "", 1, 0, 1));
    outsideprocessing.AddHistogram(TH1D("pairInfoBackgroundSameSign", "", 1, 0, 1));
    outsideprocessing.AddHistogram(TH1D("pairInfoBackgroundTrackRotation", "", 1, 0, 1));
    outsideprocessing.AddHistogram(TH1D("pairInfoBackgroundRandomTrackRotation", "", 1, 0, 1));

    outsideprocessing.AddHistogram(TH1D("Flowchart", "", 1, 0, 1));

    outsideprocessing.AddHistogram(TH1D("efficiency1", "Particle reconstruction efficiency (0.0-1.0), taken from all pairs (double-counting of the tracks possible!);efficiency;particles", 100, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("efficiency2", "Particle reconstruction efficiency (0.0-10^{-2}), taken from all pairs (double-counting of the tracks possible!);efficiency;particles", 100, 0., 1e-2));
    outsideprocessing.AddHistogram(TH1D("efficiency3", "Particle reconstruction efficiency (0.0-10^{-4}), taken from all pairs (double-counting of the tracks possible!);efficiency;particles", 100, 0., 1e-4));
    outsideprocessing.AddHistogram(TH1D("efficiency4", "Particle reconstruction efficiency (0.0-10^{-6}), taken from all pairs (double-counting of the tracks possible!);efficiency;particles", 100, 0., 1e-6));

    int nbins[] = { 300, 300, 600 };
    double nbinslow[] = { 0., -1.5, -300. };
    double nbinshigh[] = { 3., 1.5, 300. };
    outsideprocessing.AddHistogram(THnSparseD("failedPionPositive", "Reconstructed #pi^{+} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));
    outsideprocessing.AddHistogram(THnSparseD("failedKaonPositive", "Reconstructed K^{+} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));
    outsideprocessing.AddHistogram(THnSparseD("failedProtonPositive", "Reconstructed p^{+} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));
    outsideprocessing.AddHistogram(THnSparseD("failedPionNegative", "Reconstructed #pi^{-} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));
    outsideprocessing.AddHistogram(THnSparseD("failedKaonNegative", "Reconstructed K^{-} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));
    outsideprocessing.AddHistogram(THnSparseD("failedProtonNegative", "Reconstructed p^{-} with 0. efficiency;p_{T} [GeV/c];#eta;V_{z} [cm]", 3, nbins, nbinslow, nbinshigh));


    //mass histograms (signal)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //adding mass histograms grouped by category (signal)
    getCategoryHistograms(outsideprocessing, pairTab);
    //closer histograms (signal)
    outsideprocessing.AddHistogram(TH1D("MKKChi2Close", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2Close", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2Close", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //mass histograms (left all tracks) (signal, but only events with duplicates)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2OnlyEventsWithConflictingTracks", "K^{+}#pi^{-} pair, only events with conflicting tracks;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2OnlyEventsWithConflictingTracks", "K^{-}#pi^{+} pair, only events with conflicting tracks;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2OnlyEventsWithConflictingTracks", "p^{+}#pi^{-} pair, only events with conflicting tracks;m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2OnlyEventsWithConflictingTracks", "p^{-}#pi^{+} pair, only events with conflicting tracks;m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2OnlyEventsWithConflictingTracks", "K^{+}K^{-} pair, only events with conflicting tracks;m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2OnlyEventsWithConflictingTracks", "#pi^{+}#pi^{-} pair, only events with conflicting tracks;m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2OnlyEventsWithConflictingTracks", "p^{+}p^{-} pair, only events with conflicting tracks;m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (left all tracks) (signal, but only events without duplicates)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2OnlyEventsWithoutConflictingTracks", "K^{+}#pi^{-} pair, only events without conflicting tracks;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2OnlyEventsWithoutConflictingTracks", "K^{-}#pi^{+} pair, only events without conflicting tracks;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2OnlyEventsWithoutConflictingTracks", "p^{+}#pi^{-} pair, only events without conflicting tracks;m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2OnlyEventsWithoutConflictingTracks", "p^{-}#pi^{+} pair, only events without conflicting tracks;m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2OnlyEventsWithoutConflictingTracks", "K^{+}K^{-} pair, only events without conflicting tracks;m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2OnlyEventsWithoutConflictingTracks", "#pi^{+}#pi^{-} pair, only events without conflicting tracks;m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2OnlyEventsWithoutConflictingTracks", "p^{+}p^{-} pair, only events without conflicting tracks;m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (left only tracks with the lowest chi2) (signal)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2LowestChi2", "K^{+}#pi^{-} pair, lowest #chi^{2};m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2LowestChi2", "K^{-}#pi^{+} pair, lowest #chi^{2};m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2LowestChi2", "p^{+}#pi^{-} pair, lowest #chi^{2};m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2LowestChi2", "p^{-}#pi^{+} pair, lowest #chi^{2};m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2LowestChi2", "K^{+}K^{-} pair, lowest #chi^{2};m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2LowestChi2", "#pi^{+}#pi^{-} pair, lowest #chi^{2};m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2LowestChi2", "p^{+}p^{-} pair, lowest #chi^{2};m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (left only tracks with the lowest chi2) (signal, but only events with duplicates)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2OnlyEventsWithConflictingTracksLowestChi2", "K^{+}#pi^{-} pair, only events with conflicting tracks and lowest #chi^{2};m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2OnlyEventsWithConflictingTracksLowestChi2", "K^{-}#pi^{+} pair, only events with conflicting tracks and lowest #chi^{2};m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2OnlyEventsWithConflictingTracksLowestChi2", "p^{+}#pi^{-} pair, only events with conflicting tracks and lowest #chi^{2};m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2OnlyEventsWithConflictingTracksLowestChi2", "p^{-}#pi^{+} pair, only events with conflicting tracks and lowest #chi^{2};m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2OnlyEventsWithConflictingTracksLowestChi2", "K^{+}K^{-} pair, only events with conflicting tracks and lowest #chi^{2};m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2OnlyEventsWithConflictingTracksLowestChi2", "#pi^{+}#pi^{-} pair, only events with conflicting tracks and lowest #chi^{2};m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2OnlyEventsWithConflictingTracksLowestChi2", "p^{+}p^{-} pair, only events with conflicting tracks and lowest #chi^{2};m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (left only tracks with the lowest chi2) (signal, but only events without duplicates)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2OnlyEventsWithoutConflictingTracksLowestChi2", "K^{+}#pi^{-} pair, only events without conflicting tracks and lowest #chi^{2};m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2OnlyEventsWithoutConflictingTracksLowestChi2", "K^{-}#pi^{+} pair, only events without conflicting tracks and lowest #chi^{2};m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2OnlyEventsWithoutConflictingTracksLowestChi2", "p^{+}#pi^{-} pair, only events without conflicting tracks and lowest #chi^{2};m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2OnlyEventsWithoutConflictingTracksLowestChi2", "p^{-}#pi^{+} pair, only events without conflicting tracks and lowest #chi^{2};m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2OnlyEventsWithoutConflictingTracksLowestChi2", "K^{+}K^{-} pair, only events without conflicting tracks and lowest #chi^{2};m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2OnlyEventsWithoutConflictingTracksLowestChi2", "#pi^{+}#pi^{-} pair, only events without conflicting tracks and lowest #chi^{2};m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2OnlyEventsWithoutConflictingTracksLowestChi2", "p^{+}p^{-} pair, only events without conflicting tracks and lowest #chi^{2};m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (signal, cut out by cuts specific to the type of particle)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2SpecificCutRejected", "m_{K^{+}#pi^{-}} after rejecting by species-specific cuts;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2SpecificCutRejected", "m_{K^{-}#pi^{+}} after rejecting by species-specific cuts;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2SpecificCutRejected", "m_{p^{+}#pi^{-}} after rejecting by species-specific cuts;m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2SpecificCutRejected", "m_{p^{-}#pi^{+}} after rejecting by species-specific cuts;m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2SpecificCutRejected", "m_{K^{+}K^{-}} after rejecting by species-specific cuts;m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2SpecificCutRejected", "m_{#pi^{+}#pi^{-}} after rejecting by species-specific cuts;m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2SpecificCutRejected", "m_{p^{+}p^{-}} after rejecting by species-specific cuts;m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (signal unweighted, cut out by cuts specific to the type of particle)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2SpecificCutRejectedUnweighted", "m_{K^{+}#pi^{-}} (unweighted) after rejecting by species-specific cuts;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2SpecificCutRejectedUnweighted", "m_{K^{-}#pi^{+}} (unweighted) after rejecting by species-specific cuts;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2SpecificCutRejectedUnweighted", "m_{p^{+}#pi^{-}} (unweighted) after rejecting by species-specific cuts;m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2SpecificCutRejectedUnweighted", "m_{p^{-}#pi^{+}} (unweighted) after rejecting by species-specific cuts;m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2SpecificCutRejectedUnweighted", "m_{K^{+}K^{-}} (unweighted) after rejecting by species-specific cuts;m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2SpecificCutRejectedUnweighted", "m_{#pi^{+}#pi^{-}} (unweighted) after rejecting by species-specific cuts;m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2SpecificCutRejectedUnweighted", "m_{p^{+}p^{-}} (unweighted) after rejecting by species-specific cuts;m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //mass histograms (signal) with identification of the mothers
    outsideprocessing.AddHistogram(TH2D("MKpiMothersChi2", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Mother symbol", 200, 0.5, 2.0, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MpiKMothersChi2", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Mother symbol", 200, 0.5, 2.0, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MppiMothersChi2", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Mother symbol", 500, 1.0, 2.5, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MpipMothersChi2", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Mother symbol", 500, 1.0, 2.5, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MKKMothersChi2", ";m_{K^{+}K^{-}} [GeV/c^{2}];Mother symbol", 50, 0.99, 1.05, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MpipiMothersChi2", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Mother symbol", 600, 0.2, 1.4, 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("MppMothersChi2", ";m_{p^{+}p^{-}} [GeV/c^{2}];Mother symbol", 500, 1.5, 3.5, 1, 0, 1));
    //mass histograms (identified signal)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2Identified", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2Identified", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MKKChi2Identified", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    //adding mass histograms grouped by category (identified signal)
    getCategoryHistograms(outsideprocessing, shortenedPairTab, "Identified");
    //deltaT (identified signal)
    outsideprocessing.AddHistogram(TH1D("deltaT0Kpi", ";#Delta t_{K^{+}#pi^{-}} [ns];Number of pairs", 200, -10, 10));
    outsideprocessing.AddHistogram(TH1D("deltaT0piK", ";#Delta t_{K^{-}#pi^{+}} [ns];Number of pairs", 200, -10, 10));
    outsideprocessing.AddHistogram(TH1D("deltaT0KK", ";#Delta t_{K^{+}K^{-}} [ns];Number of pairs", 200, -10, 10));
    //deltaT with Starsim correction (identified signal)
    outsideprocessing.AddHistogram(TH1D("deltaT0StarsimCorrectedKpi", ";#Delta t_{K^{+}#pi^{-}} [ns];Number of pairs", 200, -10, 10));
    outsideprocessing.AddHistogram(TH1D("deltaT0StarsimCorrectedpiK", ";#Delta t_{K^{-}#pi^{+}} [ns];Number of pairs", 200, -10, 10));
    outsideprocessing.AddHistogram(TH1D("deltaT0StarsimCorrectedKK", ";#Delta t_{K^{+}K^{-}} [ns];Number of pairs", 200, -10, 10));

    //mass histograms (background, same sign)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgSameSign", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgSameSign", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgSameSign", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgSameSign", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgSameSign", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgSameSign", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgSameSign", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //closer histograms (background, same sign)
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgSameSignClose", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgSameSignClose", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgSameSignClose", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //adding mass histograms grouped by category (background, same sign)
    getCategoryHistograms(outsideprocessing, pairTab, "BcgSameSign");

    //mass histograms (background, track rotation)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgTrackRotation", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgTrackRotation", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgTrackRotation", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgTrackRotation", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgTrackRotation", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgTrackRotation", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgTrackRotation", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //closer histograms (background, track rotation)
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgTrackRotationClose", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgTrackRotationClose", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgTrackRotationClose", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //adding mass histograms grouped by category (background, track rotation)
    getCategoryHistograms(outsideprocessing, pairTab, "BcgTrackRotation");

    //mass histograms (background, random track rotation)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgRandomTrackRotation", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgRandomTrackRotation", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgRandomTrackRotation", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgRandomTrackRotation", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgRandomTrackRotation", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgRandomTrackRotation", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgRandomTrackRotation", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //closer histograms (background, random track rotation)
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgRandomTrackRotationClose", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgRandomTrackRotationClose", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgRandomTrackRotationClose", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //adding mass histograms grouped by category (background, random track rotation)
    getCategoryHistograms(outsideprocessing, pairTab, "BcgRandomTrackRotation");

    //mass histograms (background, mixed events)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgMixedEvent", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgMixedEvent", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgMixedEvent", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgMixedEvent", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgMixedEvent", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgMixedEvent", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgMixedEvent", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //closer histograms (background, mixed events)
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgMixedEventClose", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgMixedEventClose", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgMixedEventClose", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //adding mass histograms grouped by category (background, mixed events)
    getCategoryHistograms(outsideprocessing, pairTab, "BcgMixedEvent");

    //mass histograms (background, mixed events same sign)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgMixedEventSameSign", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgMixedEventSameSign", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgMixedEventSameSign", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgMixedEventSameSign", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgMixedEventSameSign", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgMixedEventSameSign", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgMixedEventSameSign", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //closer histograms (background, mixed events)
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgMixedEventSameSignClose", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgMixedEventSameSignClose", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgMixedEventSameSignClose", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 50, 0.7, 1.1));
    //adding mass histograms grouped by category (background, mixed events same sign)
    getCategoryHistograms(outsideprocessing, pairTab, "BcgMixedEventSameSign");


    //mass histograms (simulated background)
    outsideprocessing.AddHistogram(TH1D("MKpiChi2BcgSimulated", ";m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2BcgSimulated", ";m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MppiChi2BcgSimulated", ";m_{p^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MpipChi2BcgSimulated", ";m_{p^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 500, 1.0, 2.5));
    outsideprocessing.AddHistogram(TH1D("MKKChi2BcgSimulated", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 50, 0.99, 1.05));
    outsideprocessing.AddHistogram(TH1D("MpipiChi2BcgSimulated", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 600, 0.2, 1.4));
    outsideprocessing.AddHistogram(TH1D("MppChi2BcgSimulated", ";m_{p^{+}p^{-}} [GeV/c^{2}];Number of pairs", 500, 1.5, 3.5));
    //adding mass histograms grouped by category (background, simulated)
    getCategoryHistograms(outsideprocessing, shortenedPairTab, "BcgSimulated");


    //other mass histograms
    outsideprocessing.AddHistogram(TH1D("MKKSuspiciousPeakTestedAsPionPair", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 400, 0.25, 0.65));
    outsideprocessing.AddHistogram(TH1D("MKKSuspiciousPeakTestedAsPionPairNeighbourhood", ";m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 400, 0.25, 0.65));
    outsideprocessing.AddHistogram(TH1D("MKKSuspiciousPeakTestedWithStrictChi2LessThan3", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 500, 0.9, 2.4));
    outsideprocessing.AddHistogram(TH1D("MKKSuspiciousPeakTestedWithStrictChi2LessThan1", ";m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 500, 0.9, 2.4));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2NotPions", "#chi^{2}_{K^{+}#pi^{-}}<9 && #chi^{2}_{#pi^{+}#pi^{-}}#geq9;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2NotPions", "#chi^{2}_{K^{-}#pi^{+}}<9 && #chi^{2}_{#pi^{+}#pi^{-}}#geq9;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MKpiChi2YesPions", "#chi^{2}_{K^{+}#pi^{-}}<9 && #chi^{2}_{#pi^{+}#pi^{-}}<9;m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKChi2YesPions", "#chi^{2}_{K^{-}#pi^{+}}<9 && #chi^{2}_{#pi^{+}#pi^{-}}<9;m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MKpiUnderK892pipiTest", "Checking m_{#pi^{+}#pi^{-}} if m_{K^{+}#pi^{-}}<0.8 GeV/c^{2};m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.0, 1.0));
    outsideprocessing.AddHistogram(TH1D("MpiKUnderK892pipiTest", "Checking m_{#pi^{+}#pi^{-}} if m_{K^{-}#pi^{+}}<0.8 GeV/c^{2};m_{#pi^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.0, 1.0));
    outsideprocessing.AddHistogram(TH1D("MKpiUnderK892KKTest", "Checking m_{K^{+}K^{-}} if m_{K^{+}#pi^{-}}<0.8 GeV/c^{2};m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 500, 0.9, 2.4));
    outsideprocessing.AddHistogram(TH1D("MpiKUnderK892KKTest", "Checking m_{K^{+}K^{-}} if m_{K^{-}#pi^{+}}<0.8 GeV/c^{2};m_{K^{+}K^{-}} [GeV/c^{2}];Number of pairs", 500, 0.9, 2.4));
    outsideprocessing.AddHistogram(TH1D("MKpiHugeWeightsRaw", "m_{K^{+}#pi^{-}} if #varepsilon_{K^{+}#pi^{-}}<0.1 (raw);m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKHugeWeightsRaw", "m_{K^{-}#pi^{+}} if #varepsilon_{K^{-}#pi^{+}}<0.1 (raw);m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MKpiHugeWeightsWeighted", "m_{K^{+}#pi^{-}} if #varepsilon_{K^{+}#pi^{-}}<0.1 (weighted);m_{K^{+}#pi^{-}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));
    outsideprocessing.AddHistogram(TH1D("MpiKHugeWeightsWeighted", "m_{K^{-}#pi^{+}} if #varepsilon_{K^{-}#pi^{+}}<0.1 (weighted);m_{K^{-}#pi^{+}} [GeV/c^{2}];Number of pairs", 200, 0.5, 2.0));

    //other *other* histograms
    outsideprocessing.AddHistogram(TH2D("dEdxTPCEnergyLoss", "dE/dx TPC Energy loss distribution;pq [GeV/c];dE/dx [keV/cm]", 300, -3, 3, 100, 0, 40));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionX", ";x [cm];Number of events", 160, -0.8, 0.8));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionY", ";y [cm];Number of events", 160, -0.8, 0.8));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionZ", ";z [cm];Number of events", 400, -200., 200));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionTotal", ";R [cm];Number of events", 400, 0., 400));
    outsideprocessing.AddHistogram(TH1D("MxTotal", ";M_{X} [GeV/c^{2}];Number of events", 400, 0., 20.));
    outsideprocessing.AddHistogram(TH1D("XiWTotal", ";#xi_{W};Number of events", 400, -0.05, 0.35));
    outsideprocessing.AddHistogram(TH1D("XiETotal", ";#xi_{E};Number of events", 400, -0.05, 0.35));
    outsideprocessing.AddHistogram(TH2D("XiBothTotal", ";#xi_{W};#xi_{E}", 400, -0.05, 0.35, 400, -0.05, 0.35));
    outsideprocessing.AddHistogram(TH1D("PastEvents", "Number of past events used in mixed-event background;# of past events;# of event pairings", total_events_in_queue+1, 0., total_events_in_queue+1));
    outsideprocessing.AddHistogram(TH1D("WeightsLowK700Kpi", "Weights for K^{+}#pi^{-} pair with m_{K^{+}#pi^{-}} #in [0.7025, 0.7775] GeV/c^{2};weight;Number of events", 1000, 1, 101));
    outsideprocessing.AddHistogram(TH1D("WeightsHighK700Kpi", "Weights for K^{+}#pi^{-} pair with m_{K^{+}#pi^{-}} #in [0.7775, 0.8600] GeV/c^{2};weight;Number of events", 1000, 1, 101));
    outsideprocessing.AddHistogram(TH1D("WeightsLowK700piK", "Weights for K^{-}#pi^{+} pair with m_{K^{-}#pi^{+}} #in [0.7025, 0.7775] GeV/c^{2};weight;Number of events", 1000, 1, 101));
    outsideprocessing.AddHistogram(TH1D("WeightsHighK700piK", "Weights for K^{-}#pi^{+} pair with m_{K^{-}#pi^{+}} #in [0.7775, 0.8600] GeV/c^{2};weight;Number of events", 1000, 1, 101));
    outsideprocessing.AddHistogram(TH1D("OtherChi2Kpi", "#chi^{2} hypotheses for K^{+}#pi^{-} pairs;;pairs", 1, 0, 1));
    outsideprocessing.AddHistogram(TH1D("OtherChi2piK", "#chi^{2} hypotheses for K^{-}#pi^{+} pairs;;pairs", 1, 0, 1));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_Kpi", "Armenteros–Podolanski plot for K^{+}#pi^{-} pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_piK", "Armenteros–Podolanski plot for K^{-}#pi^{+} pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_total", "Armenteros–Podolanski plot for K^{#pm}#pi^{#mp} pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_Kpi_unweighted", "Armenteros–Podolanski plot for K^{+}#pi^{-} (unweighted) pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_piK_unweighted", "Armenteros–Podolanski plot for K^{-}#pi^{+} (unweighted) pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    outsideprocessing.AddHistogram(TH2D("ArmenterosPodolanski_total_unweighted", "Armenteros–Podolanski plot for K^{#pm}#pi^{#mp} (unweighted) pairs;Longitudinal momentum asymmetry;product p_{T} with relation to mother momenta [GeV/c]", 200, -1., 1, 100, 0., 1.));
    //efficiency histograms (signal, cut out by cuts specific to the type of particle)
    outsideprocessing.AddHistogram(TH1D("Kpi_SpecificCutRejectedEfficiency", "K^{+}#pi^{-} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("piK_SpecificCutRejectedEfficiency", "K^{-}#pi^{+} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("ppi_SpecificCutRejectedEfficiency", "p^{+}#pi^{-} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("pip_SpecificCutRejectedEfficiency", "p^{-}#pi^{+} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("KK_SpecificCutRejectedEfficiency", "K^{+}K^{-} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("pipi_SpecificCutRejectedEfficiency", "#pi^{+}#pi^{-} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    outsideprocessing.AddHistogram(TH1D("pp_SpecificCutRejectedEfficiency", "p^{+}p^{-} pair weight after rejecting by species-specific cuts;#varepsilon;Number of pairs", 1000, 0., 1.));
    //K*(892)/bar & phi(1020) detection efficiency histograms
    outsideprocessing.AddHistogram(TH2D("Kpi_eta_pT_detected", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    outsideprocessing.AddHistogram(TH2D("Kpi_eta_pT_total", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    outsideprocessing.AddHistogram(TH2D("piK_eta_pT_detected", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    outsideprocessing.AddHistogram(TH2D("piK_eta_pT_total", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    outsideprocessing.AddHistogram(TH2D("KK_eta_pT_detected", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    outsideprocessing.AddHistogram(TH2D("KK_eta_pT_total", ";#eta;p_{T} [GeV/c]", 150, -1.5, 1.5, 300, 0., 3.0));
    //K*(892)/bar & phi(1020) data-MC mass difference
    outsideprocessing.AddHistogram(TH1D("KpiDataMcMassDifference", "#Delta m_{K^{*}(892)}(data-MC);#Delta m [GeV/c^{2}];Number of particles", 200, -0.1, 0.1));
    outsideprocessing.AddHistogram(TH1D("piKDataMcMassDifference", "#Delta m_{K^{*}(892)}(data-MC);#Delta m [GeV/c^{2}];Number of particles", 200, -0.1, 0.1));
    outsideprocessing.AddHistogram(TH1D("KKDataMcMassDifference", "#Delta m_{#varphi(1020)}(data-MC);#Delta m [GeV/c^{2}];Number of particles", 200, -0.1, 0.1));
    //histograms for eventual cutting of mixed events
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionDifferenceX", ";#Delta x [cm];Number of event pairs", 160, -0.8, 0.8));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionDifferenceY", ";#Delta y [cm];Number of event pairs", 160, -0.8, 0.8));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionDifferenceZ", ";#Delta z [cm];Number of event pairs", 400, -200., 200));
    outsideprocessing.AddHistogram(TH1D("PrimaryVertexPositionDifferenceTotal", ";#Delta R [cm];Number of event pairs", 400, 0., 400));
    outsideprocessing.AddHistogram(TH1D("MxDifference", ";#Delta M_{X} [GeV/c^{2}];Number of event pairs", 400, -10., 10));
    outsideprocessing.AddHistogram(TH1D("MxDifferenceClose", ";#Delta M_{X} [GeV/c^{2}];Number of event pairs", 400, -0.2, 0.2));
    outsideprocessing.AddHistogram(TH1D("XiWDifference", ";#Delta #xi_{W};Number of event pairs", 400, -0.1, 0.1));
    outsideprocessing.AddHistogram(TH1D("XiEDifference", ";#Delta #xi_{E};Number of event pairs", 400, -0.1, 0.1));
    outsideprocessing.AddHistogram(TH2D("XiBothDifference", ";#Delta #xi_{W};#Delta #xi_{E}", 400, -0.1, 0.1, 400, -0.1, 0.1));

    outsideprocessing.PrintHistograms();

    //processing

    //creating local copy of PDG names database to help with concurrent reads
    std::unordered_map<int, std::string> pdgNames;
    TDatabasePDG* pdgDB = TDatabasePDG::Instance();
    const THashList* particleList = pdgDB->ParticleList();
    TIter nextParticle(particleList);
    while(TObject* obj = nextParticle()){
        auto* particle = dynamic_cast<TParticlePDG*>(obj);

        if(particle!=nullptr){
            pdgNames[particle->PdgCode()] = particle->GetName();
        }
    }

    //defining TreeProcessor
    ROOT::TTreeProcessorMT TreeProc(*upcChain, nthreads);

    //other things
    int eventsProcessed = 0;

    //defining processing function
    auto myFunction = [&](TTreeReader& myReader){
        //getting values from TChain, in-loop histogram initialization
        TTreeReaderValue<StUPCEvent> StUPCEventInstance(myReader, "mUPCEvent");
        TTreeReaderValue<StRPEvent> StRPEventInstance(myReader, "mRPEvent");
        ProcessingInsideLoop insideprocessing;
        StUPCEvent* tempUPCpointer;
        StRPEvent* tempRPpointer;
        insideprocessing.GetLocalHistograms(&outsideprocessing);

        //filling alphanumeric histograms in correct order of bins
        for(auto&& histlastname:{ "Signal", "BackgroundSameSign", "BackgroundTrackRotation", "BackgroundRandomTrackRotation" }){
            std::string histfirstname = "pairInfo";
            insideprocessing.Fill((histfirstname+histlastname).c_str(), "OK", 0.0);
            insideprocessing.Fill((histfirstname+histlastname).c_str(), "TOF wrong", 0.0);
            insideprocessing.Fill((histfirstname+histlastname).c_str(), "dEdx wrong", 0.0);
            insideprocessing.Fill((histfirstname+histlastname).c_str(), "Both wrong", 0.0);
        }
        for(auto&& temp_pair:pairTab){
            if(temp_pair!="Kpi")
                insideprocessing.Fill("OtherChi2Kpi", temp_pair.c_str(), 0.0);
            if(temp_pair!="piK")
                insideprocessing.Fill("OtherChi2piK", temp_pair.c_str(), 0.0);
        }

        //lambda for testing which tracks gave 0 efficiency (only for signal, so we can skip some checks)
        auto efficiency_testing = [&](double pair_efficiency, int total_pair_charge, std::string pairNameWithUnderscore, StUPCTrack* positive_track, StUPCTrack* negative_track, double Vz_positive, double Vz_negative, std::string loop_type, bool fill_histograms = false){
            //fallback if something broke
            if(!loadedCorrectorCorrectly)
                return 1;
            //initialsation of maps for enum->string conversion
            static std::map<PARTICLES, std::string> enum_name_map = { { PARTICLES::Pion, "Pion" },
                                                                      { PARTICLES::Kaon, "Kaon" } ,
                                                                      { PARTICLES::Proton, "Proton" } };
            static std::map<PARTICLES, std::string> enum_name_map_short = { { PARTICLES::Pion, "pi" },
                                                                            { PARTICLES::Kaon, "K" } ,
                                                                            { PARTICLES::Proton, "p" } };
            //if success, we gotta load all the variables
            double pt1 = positive_track->getPt();
            double pt2 = negative_track->getPt();
            double eta1 = positive_track->getEta();
            double eta2 = negative_track->getEta();

            //calculating corrections
            std::pair<PARTICLES, PARTICLES> id_both = getPairPID(pairNameWithUnderscore);
            const double data_first[] = { pt1, eta1, Vz_positive };
            const double data_second[] = { pt2, eta2, Vz_negative };
            double eff_first, eff_second;

            //positive
            eff_first = totalEfficiencyCorrector[total_pair_charge>=0 ? positive : negative][id_both.first]->getCombinedEfficiency(eta1, pt1, Vz_positive, total_pair_charge>=0 ? 1 : -1, enumPIDTranslator(id_both.first));
            if(eff_first==0){
                insideprocessing.Fill(("failed"+enum_name_map[id_both.first]+(total_pair_charge>=0 ? "Positive" : "Negative")).c_str(), data_first, 1.);
            }
            //negative
            eff_second = totalEfficiencyCorrector[total_pair_charge<=0 ? negative : positive][id_both.second]->getCombinedEfficiency(eta2, pt2, Vz_negative, total_pair_charge<=0 ? -1 : 1, enumPIDTranslator(id_both.second));
            if(eff_second==0){
                insideprocessing.Fill(("failed"+enum_name_map[id_both.second]+(total_pair_charge<=0 ? "Negative" : "Positive")).c_str(), data_second, 1.);
            }

            if(fill_histograms){
                insideprocessing.Fill("efficiency1", eff_first*eff_second);
                insideprocessing.Fill("efficiency2", eff_first*eff_second);
                insideprocessing.Fill("efficiency3", eff_first*eff_second);
                insideprocessing.Fill("efficiency4", eff_first*eff_second);
            }

            if(eff_first*eff_second==0){
                printf("########################################\n");
                printf("Type: %s\n", loop_type.c_str());
                printf("Track ID    efficiency  pT          eta         Vz          \n");
                printf("%-12s%-12lf%-12lf%-12lf%-12lf\n", (enum_name_map_short[id_both.first]+(total_pair_charge>=0 ? "+" : "-")).c_str(), eff_first, pt1, eta1, Vz_positive);
                printf("%-12s%-12lf%-12lf%-12lf%-12lf\n", (enum_name_map_short[id_both.second]+(total_pair_charge<=0 ? "-" : "+")).c_str(), eff_second, pt2, eta2, Vz_negative);
                printf("########################################\n");
            }

            return 0;
        };

        //helpful variables
        std::vector<StUPCTrack*> vector_Track_positive;
        std::vector<StUPCTrack*> vector_Track_negative;
        std::vector<TParticle*> vector_MC_Track_positive;
        std::vector<TParticle*> vector_MC_Track_negative;
        StUPCTrack* tempTrack;
        TLorentzVector positive_track;
        TLorentzVector negative_track;
        TLorentzVector positive_track2;
        TLorentzVector negative_track2;
        double mass, eta, pT, phi, efficiency, temp_efficiency;
        map<string, double> chi2Map;
        bool isdEdxOk, isTOFOk;
        string tempPairName;
        TRandom3 random_generator;

        //queues for vectors of tracks from previous events assigned to particular pairs
        std::map<std::string, std::deque<std::vector<StUPCTrack*>>> map_of_queue_of_previous_vector_Tracks_positive;
        std::map<std::string, std::deque<std::vector<StUPCTrack*>>> map_of_queue_of_previous_vector_Tracks_negative;
        for(auto&& temp_pair_no_underscores:pairTab){
            map_of_queue_of_previous_vector_Tracks_positive[temp_pair_no_underscores];
            map_of_queue_of_previous_vector_Tracks_negative[temp_pair_no_underscores];
        }

        //map of vectors for all interesting pairs
        std::map<std::string, std::vector<pairInfo>> all_pairs_in_event;
        for(auto&& pair_name:pairTab){
            all_pairs_in_event[pair_name] = {};
        }

        //positions of primary vertex from previous events
        std::deque<TVector3> queue_of_previous_PV_positions;
        //total central mass
        std::deque<double> queue_of_previous_Mx;
        //xi of protons
        std::deque<double> queue_of_previous_Xi_W;
        std::deque<double> queue_of_previous_Xi_E;

        //actual loop
        while(myReader.Next()){
            //in a TTree, it *would* be constant, in TChain however not necessarily
            tempUPCpointer = StUPCEventInstance.Get();
            tempRPpointer = StRPEventInstance.Get();

            //cleaning the loop
            vector_Track_positive.clear();
            vector_Track_negative.clear();
            vector_MC_Track_positive.clear();
            vector_MC_Track_negative.clear();

            //cause I want to see what's going on
            if(eventsProcessed%10000==0){
                cout<<"Processed "<<eventsProcessed<<" events"<<endl;
            }
            eventsProcessed++;

            //additional cuts that normally are used in only-RP-cuts examples
            //cause the data i used isn't properly filtered
            //making sure i don't get garbage from zerobias trigger
            insideprocessing.Fill("Flowchart", "All", 1.0);
            if(tempUPCpointer->isTrigger(570704)){
                continue;
            }
            insideprocessing.Fill("Flowchart", "Not zerobias", 1.0);
            //at least 2 good tracks
            int nOfGoodTracks = 0;
            for(int i = 0; i<tempUPCpointer->getNumberOfTracks(); i++){
                StUPCTrack* tmptrk = tempUPCpointer->getTrack(i);
                if(tmptrk->getFlag(StUPCTrack::kTof)&&tmptrk->getFlag(StUPCTrack::kPrimary)&&fabs(tmptrk->getEta())<0.9&&tmptrk->getPt()>0.2){
                    nOfGoodTracks++;
                }
            }
            if(nOfGoodTracks<2){
                continue;
            }
            insideprocessing.Fill("Flowchart", "#geq 2 ToF tracks", 1.0);
            //exactly one vertex
            if(tempUPCpointer->getNumberOfVertices()!=1){
                continue;
            }
            insideprocessing.Fill("Flowchart", "One vertex", 1.0);
            //vertex position (|Vz|<100cm)(cut dictated by efficiency corrections range)
            TVector3 PV_position(tempUPCpointer->getVertex(0)->getPosX(), tempUPCpointer->getVertex(0)->getPosY(), tempUPCpointer->getVertex(0)->getPosZ());
            insideprocessing.Fill("PrimaryVertexPositionX", PV_position.X());
            insideprocessing.Fill("PrimaryVertexPositionY", PV_position.Y());
            insideprocessing.Fill("PrimaryVertexPositionZ", PV_position.Z());
            insideprocessing.Fill("PrimaryVertexPositionTotal", PV_position.Mag());
            if(abs(PV_position.Z())>=100.){
                continue;
            }
            insideprocessing.Fill("Flowchart", "|V_{z}|<100 cm", 1.0);

            //cuts & histogram filling
            //selecting tracks matching criteria:
            //TOF
            //pt & eta 
            //Nhits

            //reusing good track counter
            nOfGoodTracks = 0;
            for(int i = 0; i<tempUPCpointer->getNumberOfTracks(); i++){
                tempTrack = tempUPCpointer->getTrack(i);
                if(!tempTrack->getFlag(StUPCTrack::kTof)){
                    continue;
                }
                if(!tempTrack->getFlag(StUPCTrack::kPrimary)){
                    continue;
                }
                if(tempTrack->getPt()<=0.2 or fabs(tempTrack->getEta())>=0.9){
                    continue;
                }
                if(tempTrack->getNhits()<=20){
                    continue;
                }
                //grouping properly reconstructed particles by their charge
                if(tempTrack->getCharge()>0){
                    vector_Track_positive.push_back(tempTrack);
                    vector_MC_Track_positive.push_back(tempUPCpointer->getMCParticle(tempTrack->getIdTruth()-1));
                } else{
                    vector_Track_negative.push_back(tempTrack);
                    vector_MC_Track_negative.push_back(tempUPCpointer->getMCParticle(tempTrack->getIdTruth()-1));
                }
                nOfGoodTracks++;
                //filling dE/dx (with the same cuts as in MC_signal_id etc.)
                if(tempTrack->getNhitsDEdx()>=15&&tempTrack->getTofPathLength()>0&&tempTrack->getTofTime()>0){
                    TVector3 temp_momentum;
                    tempTrack->getMomentum(temp_momentum);
                    insideprocessing.Fill("dEdxTPCEnergyLoss", temp_momentum.Mag()*tempTrack->getCharge(), tempTrack->getDEdxSignal()*1e6);
                }
            }

            //filling a chi2 map with keys for all the possibilities
            for(auto const& imap:sigmaMap){
                chi2Map.insert({ imap.first, 0. });
            }

            //filling other one-in-an-event histograms
            if(data_type!=DATA_TYPE::starsim){
                double Mx = tempRPpointer->getTrack(0)->xi(beamMomentum)*tempRPpointer->getTrack(1)->xi(beamMomentum)*510.;
                insideprocessing.Fill("MxTotal", Mx);
                double Xi_W, Xi_E;
                if(tempRPpointer->getTrack(0)->branch()==WU||tempRPpointer->getTrack(0)->branch()==WD){
                    Xi_W = tempRPpointer->getTrack(0)->xi(beamMomentum);
                    Xi_E = tempRPpointer->getTrack(1)->xi(beamMomentum);
                } else{
                    Xi_W = tempRPpointer->getTrack(1)->xi(beamMomentum);
                    Xi_E = tempRPpointer->getTrack(0)->xi(beamMomentum);
                }
                insideprocessing.Fill("XiWTotal", Xi_W);
                insideprocessing.Fill("XiETotal", Xi_E);
                insideprocessing.Fill("XiBothTotal", Xi_W, Xi_E);
            }

            //looping through the MC particles to fish out the K*(892) and phi(1020)
            if(data_type!=DATA_TYPE::data){
                for(size_t MC_particle = 0; MC_particle<tempUPCpointer->getNumberOfMCParticles(); MC_particle++){
                    TParticle* temp_MC = tempUPCpointer->getMCParticle(MC_particle);
                    if(temp_MC->GetPdgCode()==313)//K*0
                        insideprocessing.Fill("Kpi_eta_pT_total", temp_MC->Eta(), temp_MC->Pt());
                    if(temp_MC->GetPdgCode()==-313)//K*0_bar
                        insideprocessing.Fill("piK_eta_pT_total", temp_MC->Eta(), temp_MC->Pt());
                    if(temp_MC->GetPdgCode()==333)//phi
                        insideprocessing.Fill("KK_eta_pT_total", temp_MC->Eta(), temp_MC->Pt());
                }
            }

            //########## SIGNAL EXTRACTION ###############

            //clearing vector of track pairs and resetting info about duplicates
            for(auto&& pair_name:pairTab){
                all_pairs_in_event[pair_name].clear();
            }

            //loop through identified particles (signal)
            for(long unsigned int i = 0; i<vector_Track_positive.size(); i++){
                for(long unsigned int j = 0; j<vector_Track_negative.size(); j++){
                    isdEdxOk = (vector_Track_positive[i]->getNhitsDEdx()>=15)&&(vector_Track_negative[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_positive[i]->getTofPathLength()>0)&&(vector_Track_positive[i]->getTofTime()>0)&&(vector_Track_negative[j]->getTofPathLength()>0)&&(vector_Track_negative[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoSignal", "OK", 1.0);
                    } else if(isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoSignal", "TOF wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoSignal", "dEdx wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoSignal", "Both wrong", 1.0);
                        continue;
                    }

                    //chi2
                    for(size_t pos = 0; pos<nParticlesExtended; pos++){
                        for(size_t neg = 0; neg<nParticlesExtended; neg++){
                            tempPairName = particleNicks[pos]+"_"+particleNicks[neg];
                            if(data_type==DATA_TYPE::starsim){
                                chi2Map[tempPairName] = getChi2StarsimCorrected(vector_Track_positive[i], vector_Track_negative[j], pos, neg, sigmaMap[tempPairName]);
                            } else{
                                chi2Map[tempPairName] = getChi2(vector_Track_positive[i], vector_Track_negative[j], pos, neg, sigmaMap[tempPairName]);
                            }
                        }
                    }

                    //chi2 test
                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                            std::string temp_pair = pairTab[pair_number];

                            //calculating physics (general)
                            vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[pairPID.second]);
                            mass = (positive_track+negative_track).M();
                            eta = (positive_track+negative_track).Eta();
                            pT = (positive_track+negative_track).Pt();
                            efficiency = efficiency_coefficient(0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z());
                            efficiency_testing(efficiency, 0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z(), "Signal", true);
                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j])){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2SpecificCutRejected").c_str(), mass, 1./efficiency);
                                insideprocessing.Fill(("M"+temp_pair+"Chi2SpecificCutRejectedUnweighted").c_str(), mass);
                                insideprocessing.Fill((temp_pair+"_SpecificCutRejectedEfficiency").c_str(), efficiency);
                                continue;
                            }
                            //filling histograms
                            insideprocessing.Fill(("M"+temp_pair+"Chi2").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2eta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2pT").c_str(), mass, pT, 1./efficiency);
                            //simulation specific functions
                            if(data_type!=DATA_TYPE::data){
                                std::string motherName = "nonresonant";
                                if(getMother(tempUPCpointer, vector_MC_Track_positive[i], vector_MC_Track_negative[j])!=nullptr){
                                    //getting name in a way that does not upset internal ROOT database with concurrent reads
                                    int motherPDG = getMother(tempUPCpointer, vector_MC_Track_positive[i], vector_MC_Track_negative[j])->GetPdgCode();
                                    auto it = pdgNames.find(motherPDG);
                                    if(it!=pdgNames.end()){
                                        motherName = it->second;
                                    } else{
                                        motherName = "PDG_"+std::to_string(motherPDG);
                                    }
                                    //filling only histograms with confirmed mothers
                                    if(motherName=="K*0"&&temp_pair=="Kpi"){
                                        insideprocessing.Fill("MKpiChi2Identified", mass);
                                        insideprocessing.Fill("MKpiChi2Identifiedeta", mass, eta);
                                        insideprocessing.Fill("MKpiChi2IdentifiedpT", mass, pT);
                                        insideprocessing.Fill("deltaT0Kpi", DeltaT0(vector_Track_positive[i], vector_Track_negative[j], particleMass[Kaon], particleMass[Pion]));
                                        insideprocessing.Fill("deltaT0StarsimCorrectedKpi", DeltaT0StarsimCorrected(vector_Track_positive[i], vector_Track_negative[j], particleMass[Kaon], particleMass[Pion]));
                                        positive_track2.SetPxPyPzE(vector_MC_Track_positive[i]->Px(), vector_MC_Track_positive[i]->Py(), vector_MC_Track_positive[i]->Pz(), vector_MC_Track_positive[i]->Energy());
                                        negative_track2.SetPxPyPzE(vector_MC_Track_negative[j]->Px(), vector_MC_Track_negative[j]->Py(), vector_MC_Track_negative[j]->Pz(), vector_MC_Track_negative[j]->Energy());
                                        insideprocessing.Fill("Kpi_eta_pT_detected", (positive_track2+negative_track2).Eta(), (positive_track2+negative_track2).Pt());
                                        insideprocessing.Fill("KpiDataMcMassDifference", mass-(positive_track2+negative_track2).M());
                                    }
                                    if(motherName=="K*0_bar"&&temp_pair=="piK"){
                                        insideprocessing.Fill("MpiKChi2Identified", mass);
                                        insideprocessing.Fill("MpiKChi2Identifiedeta", mass, eta);
                                        insideprocessing.Fill("MpiKChi2IdentifiedpT", mass, pT);
                                        insideprocessing.Fill("deltaT0piK", DeltaT0(vector_Track_positive[i], vector_Track_negative[j], particleMass[Pion], particleMass[Kaon]));
                                        insideprocessing.Fill("deltaT0StarsimCorrectedpiK", DeltaT0StarsimCorrected(vector_Track_positive[i], vector_Track_negative[j], particleMass[Pion], particleMass[Kaon]));
                                        positive_track2.SetPxPyPzE(vector_MC_Track_positive[i]->Px(), vector_MC_Track_positive[i]->Py(), vector_MC_Track_positive[i]->Pz(), vector_MC_Track_positive[i]->Energy());
                                        negative_track2.SetPxPyPzE(vector_MC_Track_negative[j]->Px(), vector_MC_Track_negative[j]->Py(), vector_MC_Track_negative[j]->Pz(), vector_MC_Track_negative[j]->Energy());
                                        insideprocessing.Fill("piK_eta_pT_detected", (positive_track2+negative_track2).Eta(), (positive_track2+negative_track2).Pt());
                                        insideprocessing.Fill("piKDataMcMassDifference", mass-(positive_track2+negative_track2).M());
                                    }
                                    if(motherName=="phi"&&temp_pair=="KK"){
                                        insideprocessing.Fill("MKKChi2Identified", mass);
                                        insideprocessing.Fill("MKKChi2Identifiedeta", mass, eta);
                                        insideprocessing.Fill("MKKChi2IdentifiedpT", mass, pT);
                                        insideprocessing.Fill("deltaT0KK", DeltaT0(vector_Track_positive[i], vector_Track_negative[j], particleMass[Kaon], particleMass[Kaon]));
                                        insideprocessing.Fill("deltaT0StarsimCorrectedKK", DeltaT0StarsimCorrected(vector_Track_positive[i], vector_Track_negative[j], particleMass[Kaon], particleMass[Kaon]));
                                        positive_track2.SetPxPyPzE(vector_MC_Track_positive[i]->Px(), vector_MC_Track_positive[i]->Py(), vector_MC_Track_positive[i]->Pz(), vector_MC_Track_positive[i]->Energy());
                                        negative_track2.SetPxPyPzE(vector_MC_Track_negative[j]->Px(), vector_MC_Track_negative[j]->Py(), vector_MC_Track_negative[j]->Pz(), vector_MC_Track_negative[j]->Energy());
                                        insideprocessing.Fill("KK_eta_pT_detected", (positive_track2+negative_track2).Eta(), (positive_track2+negative_track2).Pt());
                                        insideprocessing.Fill("KKDataMcMassDifference", mass-(positive_track2+negative_track2).M());
                                    }
                                }
                                if(motherName!="K*0"&&temp_pair=="Kpi"){
                                    insideprocessing.Fill("MKpiChi2BcgSimulated", mass);
                                    insideprocessing.Fill("MKpiChi2BcgSimulatedeta", mass, eta);
                                    insideprocessing.Fill("MKpiChi2BcgSimulatedpT", mass, pT);
                                }
                                if(motherName!="K*0_bar"&&temp_pair=="piK"){
                                    insideprocessing.Fill("MpiKChi2BcgSimulated", mass);
                                    insideprocessing.Fill("MpiKChi2BcgSimulatedeta", mass, eta);
                                    insideprocessing.Fill("MpiKChi2BcgSimulatedpT", mass, pT);
                                }
                                if(motherName!="phi"&&temp_pair=="KK"){
                                    insideprocessing.Fill("MKKChi2BcgSimulated", mass);
                                    insideprocessing.Fill("MKKChi2BcgSimulatedeta", mass, eta);
                                    insideprocessing.Fill("MKKChi2BcgSimulatedpT", mass, pT);
                                }
                                insideprocessing.Fill(("M"+temp_pair+"MothersChi2").c_str(), mass, motherName.c_str(), 1.0);
                            }

                            //filling pairInfo vector to retrieve smallest chi2 pairs and check for duplicates
                            all_pairs_in_event[temp_pair].push_back(make_pairInfo(i, j, chi2Map[pairTabWithUnderscores[pair_number]], mass, efficiency, pT, eta));

                            //calculating physics (specific)
                            //filling smaller ranges
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2Close").c_str(), mass, 1./efficiency);
                            }
                            //filling A-P plot
                            if(temp_pair=="Kpi"||temp_pair=="piK"){
                                TVector3 mother_momentum = (positive_track+negative_track).Vect();
                                double pT_mother = positive_track.Perp(mother_momentum);
                                double pL_positive = positive_track.Vect().Dot(mother_momentum.Unit());
                                double pL_negative = negative_track.Vect().Dot(mother_momentum.Unit());
                                double alpha = (pL_positive-pL_negative)/(pL_positive+pL_negative);
                                insideprocessing.Fill(("ArmenterosPodolanski_"+temp_pair).c_str(), alpha, pT_mother, 1./efficiency);
                                insideprocessing.Fill("ArmenterosPodolanski_total", alpha, pT_mother, 1./efficiency);
                                insideprocessing.Fill(("ArmenterosPodolanski_"+temp_pair+"_unweighted").c_str(), alpha, pT_mother);
                                insideprocessing.Fill("ArmenterosPodolanski_total_unweighted", alpha, pT_mother);
                            }
                            //checking raw and weighted mass distributions for pairs with small efficiency
                            if((temp_pair=="Kpi"||temp_pair=="piK")&&efficiency<0.1){
                                insideprocessing.Fill(("M"+temp_pair+"HugeWeightsRaw").c_str(), mass);
                                insideprocessing.Fill(("M"+temp_pair+"HugeWeightsWeighted").c_str(), mass, 1./efficiency);
                            }
                            //checking chi2 misidentification for Kpi and piK pairs
                            for(size_t temp_pair_number = 0; temp_pair_number<pairTabWithUnderscores.size(); temp_pair_number++){
                                //checks if currently analising Kpi/piK pair
                                //checks chi2 of another pair
                                //checks if another pair is different from Kpi/piK
                                if(pairTab[pair_number]=="Kpi"&&chi2Map[pairTabWithUnderscores[temp_pair_number]]<9&&pair_number!=temp_pair_number){
                                    insideprocessing.Fill("OtherChi2Kpi", pairTab[temp_pair_number].c_str(), 1.0);
                                }
                                if(pairTab[pair_number]=="piK"&&chi2Map[pairTabWithUnderscores[temp_pair_number]]<9&&pair_number!=temp_pair_number){
                                    insideprocessing.Fill("OtherChi2piK", pairTab[temp_pair_number].c_str(), 1.0);
                                }
                            }
                            //checking the share of pipi pairs (and so, K0S) in Kpi/piK pairs
                            if((temp_pair=="Kpi"||temp_pair=="piK")){
                                if(chi2Map["pi_pi"]<9){
                                    insideprocessing.Fill(("M"+temp_pair+"Chi2YesPions").c_str(), mass, 1./efficiency);
                                } else{
                                    insideprocessing.Fill(("M"+temp_pair+"Chi2NotPions").c_str(), mass, 1./efficiency);
                                }
                            }
                            //checking the mass of Kpi pairs below K*(892) peak (m<0.8) under pion-pion mass assumption
                            if((temp_pair=="Kpi"||temp_pair=="piK")&&mass<0.8){
                                vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[Pion]);
                                vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[Pion]);
                                insideprocessing.Fill(("M"+temp_pair+"UnderK892pipiTest").c_str(), (positive_track+negative_track).M(), 1./efficiency);
                            }
                            //checking the mass of Kpi pairs below K*(892) peak (m<0.8) under kaon-kaon mass assumption
                            if((temp_pair=="Kpi"||temp_pair=="piK")&&mass<0.8){
                                vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[Kaon]);
                                vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[Kaon]);
                                insideprocessing.Fill(("M"+temp_pair+"UnderK892KKTest").c_str(), (positive_track+negative_track).M(), 1./efficiency);
                            }
                            //checking the weights in K*(700) region
                            if((temp_pair=="Kpi"||temp_pair=="piK")&&0.7025<mass&&mass<0.8600){
                                if(mass<0.7775){
                                    insideprocessing.Fill(("WeightsLowK700"+temp_pair).c_str(), 1./efficiency);
                                } else{
                                    insideprocessing.Fill(("WeightsHighK700"+temp_pair).c_str(), 1./efficiency);
                                }
                            }
                            //checking the share of pipi pairs (and so, K0S) in KK pairs
                            if(temp_pair=="KK"){
                                //test of suspicious peak and its neighbourhood
                                if(chi2Map["K_K"]<3){
                                    insideprocessing.Fill("MKKSuspiciousPeakTestedWithStrictChi2LessThan3", mass, 1./efficiency);
                                }
                                if(chi2Map["K_K"]<1){
                                    insideprocessing.Fill("MKKSuspiciousPeakTestedWithStrictChi2LessThan1", mass, 1./efficiency);
                                }
                                temp_efficiency = efficiency_coefficient(0, "pi_pi", vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z());
                                if(1.06<mass&&mass<1.08){
                                    vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[Pion]);
                                    vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[Pion]);
                                    insideprocessing.Fill("MKKSuspiciousPeakTestedAsPionPair", (positive_track+negative_track).M(), 1./temp_efficiency);
                                } else if(1.05<mass&&mass<1.09){
                                    vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[Pion]);
                                    vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[Pion]);
                                    insideprocessing.Fill("MKKSuspiciousPeakTestedAsPionPairNeighbourhood", (positive_track+negative_track).M(), 1./temp_efficiency);
                                }
                            }
                            //end of chi2 test
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }

            //operations on pairs
            for(auto&& pair_name:pairTab){
                //sorting ascending by chi2
                std::sort(all_pairs_in_event[pair_name].begin(), all_pairs_in_event[pair_name].end(), [](pairInfo a, pairInfo b){return a.chi2<b.chi2;});

                //go through the pairs and check if duplicate exists in this event
                bool exists_duplicate_in_event = false;
                for(size_t i = 0; i+1<all_pairs_in_event[pair_name].size(); i++){
                    for(size_t j = i+1; j<all_pairs_in_event[pair_name].size(); j++){
                        if(all_pairs_in_event[pair_name][i].trackIndex1==all_pairs_in_event[pair_name][j].trackIndex1||all_pairs_in_event[pair_name][i].trackIndex2==all_pairs_in_event[pair_name][j].trackIndex2){
                            exists_duplicate_in_event = true;
                            break;
                        }
                    }
                    if(exists_duplicate_in_event){
                        break;
                    }
                }

                //go through pairs again and check if *given exact pair* is a duplicate
                for(size_t i = 0; i<all_pairs_in_event[pair_name].size(); i++){
                    //duplicate check for i-th entry
                    bool is_duplicate = false;
                    //we go from current back to 0th, because the first one obviously will be fine
                    //and it's the next ones (with bigger chi2) sharing tracks that we need to throw out
                    for(int j = i-1; j>=0; j--){
                        if(all_pairs_in_event[pair_name][i].trackIndex1==all_pairs_in_event[pair_name][j].trackIndex1||all_pairs_in_event[pair_name][i].trackIndex2==all_pairs_in_event[pair_name][j].trackIndex2){
                            is_duplicate = true;
                            break;
                        }
                    }

                    //filling lowest chi2 tracks (the only one without the "duplicate" flag amongst those sharing one of the tracks)
                    //in order of having duplicate tracks in the event:
                    // - doesn't matter
                    // - exists a duplicate track
                    // - doesn't exist a duplicate track
                    if(!is_duplicate){
                        insideprocessing.Fill(("M"+pair_name+"Chi2LowestChi2").c_str(), all_pairs_in_event[pair_name][i].mass, 1./all_pairs_in_event[pair_name][i].efficiency);
                        if(exists_duplicate_in_event){
                            insideprocessing.Fill(("M"+pair_name+"Chi2OnlyEventsWithConflictingTracksLowestChi2").c_str(), all_pairs_in_event[pair_name][i].mass, 1./all_pairs_in_event[pair_name][i].efficiency);
                        } else{
                            insideprocessing.Fill(("M"+pair_name+"Chi2OnlyEventsWithoutConflictingTracksLowestChi2").c_str(), all_pairs_in_event[pair_name][i].mass, 1./all_pairs_in_event[pair_name][i].efficiency);
                        }
                    }

                    //filling all the tracks, no matter the chi2 score (and no matter the duplicate status, hence there is no "else" from previous "if" here)
                    if(exists_duplicate_in_event){
                        insideprocessing.Fill(("M"+pair_name+"Chi2OnlyEventsWithConflictingTracks").c_str(), all_pairs_in_event[pair_name][i].mass, 1./all_pairs_in_event[pair_name][i].efficiency);
                    } else{
                        insideprocessing.Fill(("M"+pair_name+"Chi2OnlyEventsWithoutConflictingTracks").c_str(), all_pairs_in_event[pair_name][i].mass, 1./all_pairs_in_event[pair_name][i].efficiency);
                    }

                }

                //GUIDE TO FILLING:
                //mass histograms (signal) NOT IN HERE
                // "MKpiChi2"
                //mass histograms (left all tracks) (signal, but only events with duplicates)
                // "MKpiChi2OnlyEventsWithConflictingTracks"
                //mass histograms (left all tracks) (signal, but only events without duplicates)
                // "MKpiChi2OnlyEventsWithoutConflictingTracks"
                //mass histograms (left only tracks with the lowest chi2) (signal)
                // "MKpiChi2LowestChi2"
                //mass histograms (left only tracks with the lowest chi2) (signal, but only events with duplicates)
                // "MKpiChi2OnlyEventsWithConflictingTracksLowestChi2"
                //mass histograms (left only tracks with the lowest chi2) (signal, but only events without duplicates)
                // "MKpiChi2OnlyEventsWithoutConflictingTracksLowestChi2"
            }


            //########## BACKGROUND EXTRACTION (SAME-SIGN) ###############

            //loop through identified particles (background, same-sign positive)
            for(long int i = 0; i+1<vector_Track_positive.size(); i++){
                for(long int j = i+1; j<vector_Track_positive.size(); j++){
                    isdEdxOk = (vector_Track_positive[i]->getNhitsDEdx()>=15)&&(vector_Track_positive[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_positive[i]->getTofPathLength()>0)&&(vector_Track_positive[i]->getTofTime()>0)&&(vector_Track_positive[j]->getTofPathLength()>0)&&(vector_Track_positive[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "OK", 1.0);
                    } else if(isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "TOF wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "dEdx wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "Both wrong", 1.0);
                        continue;
                    }

                    //chi2
                    for(size_t pos1 = 0; pos1<nParticlesExtended; pos1++){
                        for(size_t pos2 = 0; pos2<nParticlesExtended; pos2++){
                            tempPairName = particleNicks[pos1]+"_"+particleNicks[pos2];
                            chi2Map[tempPairName] = getChi2(vector_Track_positive[i], vector_Track_positive[j], pos1, pos2, sigmaMap[tempPairName]);
                        }
                    }

                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                            std::string temp_pair = pairTab[pair_number];
                            std::string reverse_temp_pair = reversePairAndRemoveUnderscore(pairTabWithUnderscores[pair_number]);

                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(reversePair(pairTabWithUnderscores[pair_number]), vector_Track_positive[i], vector_Track_positive[j])){
                                continue;
                            }

                            //calculating physics (general)
                            vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            vector_Track_positive[j]->getLorentzVector(positive_track2, particleMass[pairPID.second]);
                            mass = (positive_track+positive_track2).M();
                            eta = (positive_track+positive_track2).Eta();
                            pT = (positive_track+positive_track2).Pt();
                            efficiency = efficiency_coefficient(2, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_positive[j], PV_position.Z(), PV_position.Z());
                            efficiency_testing(efficiency, 2, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_positive[j], PV_position.Z(), PV_position.Z(), "Same-sign background (positive)");
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSign").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSigneta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSignpT").c_str(), mass, pT, 1./efficiency);
                            if(temp_pair!=reverse_temp_pair){
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSign").c_str(), mass, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSigneta").c_str(), mass, eta, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSignpT").c_str(), mass, pT, 1./efficiency);
                            }

                            //calculating physics (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSignClose").c_str(), mass, 1./efficiency);
                                if(temp_pair!=reverse_temp_pair){
                                    insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSignClose").c_str(), mass, 1./efficiency);
                                }
                            }
                            //end of chi2 test
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }
            //loop through identified particles (background, same-sign negative)
            for(long int i = 0; i+1<vector_Track_negative.size(); i++){
                for(long int j = i+1; j<vector_Track_negative.size(); j++){
                    isdEdxOk = (vector_Track_negative[i]->getNhitsDEdx()>=15)&&(vector_Track_negative[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_negative[i]->getTofPathLength()>0)&&(vector_Track_negative[i]->getTofTime()>0)&&(vector_Track_negative[j]->getTofPathLength()>0)&&(vector_Track_negative[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "OK", 1.0);
                    } else if(isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "TOF wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "dEdx wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundSameSign", "Both wrong", 1.0);
                        continue;
                    }

                    //chi2
                    for(size_t neg1 = 0; neg1<nParticlesExtended; neg1++){
                        for(size_t neg2 = 0; neg2<nParticlesExtended; neg2++){
                            tempPairName = particleNicks[neg1]+"_"+particleNicks[neg2];
                            chi2Map[tempPairName] = getChi2(vector_Track_negative[i], vector_Track_negative[j], neg1, neg2, sigmaMap[tempPairName]);
                        }
                    }

                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                            std::string temp_pair = pairTab[pair_number];
                            std::string reverse_temp_pair = reversePairAndRemoveUnderscore(pairTabWithUnderscores[pair_number]);

                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(reversePair(pairTabWithUnderscores[pair_number]), vector_Track_negative[i], vector_Track_negative[j])){
                                continue;
                            }

                            //calculating physics (general)
                            vector_Track_negative[i]->getLorentzVector(negative_track, particleMass[pairPID.first]);
                            vector_Track_negative[j]->getLorentzVector(negative_track2, particleMass[pairPID.second]);
                            mass = (negative_track+negative_track2).M();
                            eta = (negative_track+negative_track2).Eta();
                            pT = (negative_track+negative_track2).Pt();
                            efficiency = efficiency_coefficient(-2, pairTabWithUnderscores[pair_number], vector_Track_negative[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z());
                            efficiency_testing(efficiency, -2, pairTabWithUnderscores[pair_number], vector_Track_negative[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z(), "Same-sign background (negative)");
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSign").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSigneta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSignpT").c_str(), mass, pT, 1./efficiency);
                            if(temp_pair!=reverse_temp_pair){
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSign").c_str(), mass, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSigneta").c_str(), mass, eta, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSignpT").c_str(), mass, pT, 1./efficiency);
                            }

                            //calculating physics (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgSameSignClose").c_str(), mass, 1./efficiency);
                                if(temp_pair!=reverse_temp_pair){
                                    insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgSameSignClose").c_str(), mass, 1./efficiency);
                                }
                            }
                            //end of chi2 test
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }

            //########## BACKGROUND EXTRACTION (TRACK ROTATION) ###############

            //loop through identified particles (track rotation)
            for(long unsigned int i = 0; i<vector_Track_positive.size(); i++){
                for(long unsigned int j = 0; j<vector_Track_negative.size(); j++){
                    isdEdxOk = (vector_Track_positive[i]->getNhitsDEdx()>=15)&&(vector_Track_negative[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_positive[i]->getTofPathLength()>0)&&(vector_Track_positive[i]->getTofTime()>0)&&(vector_Track_negative[j]->getTofPathLength()>0)&&(vector_Track_negative[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundTrackRotation", "OK", 1.0);
                    } else if(isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundTrackRotation", "TOF wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundTrackRotation", "dEdx wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundTrackRotation", "Both wrong", 1.0);
                        continue;
                    }

                    //chi2
                    for(size_t pos = 0; pos<nParticlesExtended; pos++){
                        for(size_t neg = 0; neg<nParticlesExtended; neg++){
                            tempPairName = particleNicks[pos]+"_"+particleNicks[neg];
                            chi2Map[tempPairName] = getChi2(vector_Track_positive[i], vector_Track_negative[j], pos, neg, sigmaMap[tempPairName]);
                        }
                    }

                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                            std::string temp_pair = pairTab[pair_number];

                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j])){
                                continue;
                            }

                            //calculating physics (general)
                            vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[pairPID.second]);
                            //track rotation (rotating only the negative one)
                            negative_track.RotateZ(TMath::Pi());
                            //the rest as usual
                            mass = (positive_track+negative_track).M();
                            eta = (positive_track+negative_track).Eta();
                            pT = (positive_track+negative_track).Pt();
                            efficiency = efficiency_coefficient(0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z());
                            efficiency_testing(efficiency, 0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z(), "Track rotation background");
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgTrackRotation").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgTrackRotationeta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgTrackRotationpT").c_str(), mass, pT, 1./efficiency);

                            //calculating physics (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgTrackRotationClose").c_str(), mass, 1./efficiency);
                            }
                            //end of chi2 test
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }

            //########## BACKGROUND EXTRACTION (RANDOM TRACK ROTATION) ###############

            //loop through identified particles (track rotation)
            for(long unsigned int i = 0; i<vector_Track_positive.size(); i++){
                for(long unsigned int j = 0; j<vector_Track_negative.size(); j++){
                    isdEdxOk = (vector_Track_positive[i]->getNhitsDEdx()>=15)&&(vector_Track_negative[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_positive[i]->getTofPathLength()>0)&&(vector_Track_positive[i]->getTofTime()>0)&&(vector_Track_negative[j]->getTofPathLength()>0)&&(vector_Track_negative[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundRandomTrackRotation", "OK", 1.0);
                    } else if(isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundRandomTrackRotation", "TOF wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundRandomTrackRotation", "dEdx wrong", 1.0);
                        continue;
                    } else if(!isdEdxOk&&!isTOFOk){
                        insideprocessing.Fill("pairInfoBackgroundRandomTrackRotation", "Both wrong", 1.0);
                        continue;
                    }

                    //chi2
                    for(size_t pos = 0; pos<nParticlesExtended; pos++){
                        for(size_t neg = 0; neg<nParticlesExtended; neg++){
                            tempPairName = particleNicks[pos]+"_"+particleNicks[neg];
                            chi2Map[tempPairName] = getChi2(vector_Track_positive[i], vector_Track_negative[j], pos, neg, sigmaMap[tempPairName]);
                        }
                    }


                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                            std::string temp_pair = pairTab[pair_number];

                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j])){
                                continue;
                            }

                            //calculating physics (general)
                            vector_Track_positive[i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            vector_Track_negative[j]->getLorentzVector(negative_track, particleMass[pairPID.second]);
                            //track rotation (rotating only the negative one)
                            negative_track.RotateZ(random_generator.Uniform(2*TMath::Pi()));
                            //the rest as usual
                            mass = (positive_track+negative_track).M();
                            eta = (positive_track+negative_track).Eta();
                            pT = (positive_track+negative_track).Pt();
                            efficiency = efficiency_coefficient(0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z());
                            efficiency_testing(efficiency, 0, pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j], PV_position.Z(), PV_position.Z(), "Random track rotation background");
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgRandomTrackRotation").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgRandomTrackRotationeta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgRandomTrackRotationpT").c_str(), mass, pT, 1./efficiency);

                            //calculating physics (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgRandomTrackRotationClose").c_str(), mass, 1./efficiency);
                            }
                            //end of chi2 test
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }

            //########## BACKGROUND EXTRACTION (MIXED EVENT TECHNIQUES) ###############

            //TODO: have a mechanism to remove possible duplicates
            //as in, positive track matching to two negatives gets counted twice

            //picking pairs good for comparing with previous ones (and saving as ones)
            //we load the queue with the copy of the current event
            for(auto&& temp_pair_no_underscores:pairTab){
                map_of_queue_of_previous_vector_Tracks_positive[temp_pair_no_underscores].emplace_back();
                map_of_queue_of_previous_vector_Tracks_negative[temp_pair_no_underscores].emplace_back();
            }

            for(long unsigned int i = 0; i<vector_Track_positive.size(); i++){
                for(long unsigned int j = 0; j<vector_Track_negative.size(); j++){
                    isdEdxOk = (vector_Track_positive[i]->getNhitsDEdx()>=15)&&(vector_Track_negative[j]->getNhitsDEdx()>=15);
                    isTOFOk = (vector_Track_positive[i]->getTofPathLength()>0)&&(vector_Track_positive[i]->getTofTime()>0)&&(vector_Track_negative[j]->getTofPathLength()>0)&&(vector_Track_negative[j]->getTofTime()>0);
                    if(isdEdxOk&&isTOFOk){
                        ///pair is ok for harvesting
                    } else{
                        continue;
                    }

                    //chi2
                    for(size_t pos = 0; pos<nParticlesExtended; pos++){
                        for(size_t neg = 0; neg<nParticlesExtended; neg++){
                            tempPairName = particleNicks[pos]+"_"+particleNicks[neg];
                            chi2Map[tempPairName] = getChi2(vector_Track_positive[i], vector_Track_negative[j], pos, neg, sigmaMap[tempPairName]);
                        }
                    }

                    //copying tracks
                    for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                        if(chi2Map[pairTabWithUnderscores[pair_number]]<9){
                            //getting all the indentificators out
                            std::string temp_pair = pairTab[pair_number];

                            //testing custom particle limits (in particular (not yet, TODO) Kaon_pT>0.25)
                            if(!limitsForParticles(pairTabWithUnderscores[pair_number], vector_Track_positive[i], vector_Track_negative[j])){
                                continue;
                            }

                            //positive
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().push_back(new StUPCTrack());
                            vector_Track_positive[i]->getPtEtaPhi(pT, eta, phi);
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().back()->setPtEtaPhi(pT, eta, phi);
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().back()->setNhitsDEdx(vector_Track_positive[i]->getNhitsDEdx());
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().back()->setTofPathLength(vector_Track_positive[i]->getTofPathLength());
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().back()->setTofTime(vector_Track_positive[i]->getTofTime());
                            for(size_t part = 0; part<nParticlesExtended; part++){
                                map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().back()->setNSigmasTPC(static_cast<StUPCTrack::Part>(part), vector_Track_positive[i]->getNSigmasTPC(static_cast<StUPCTrack::Part>(part)));
                            }
                            //negative
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().push_back(new StUPCTrack());
                            vector_Track_negative[j]->getPtEtaPhi(pT, eta, phi);
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().back()->setPtEtaPhi(pT, eta, phi);
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().back()->setNhitsDEdx(vector_Track_negative[j]->getNhitsDEdx());
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().back()->setTofPathLength(vector_Track_negative[j]->getTofPathLength());
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().back()->setTofTime(vector_Track_negative[j]->getTofTime());
                            for(size_t part = 0; part<nParticlesExtended; part++){
                                map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().back()->setNSigmasTPC(static_cast<StUPCTrack::Part>(part), vector_Track_negative[j]->getNSigmasTPC(static_cast<StUPCTrack::Part>(part)));
                            }

                            //end of filling current event
                        }
                        //end of pair loop
                    }
                    //end of innermost vector pair loop
                }
            }
            //noting current position of primary vertex and other values
            queue_of_previous_PV_positions.emplace_back(tempUPCpointer->getVertex(0)->getPosX(), tempUPCpointer->getVertex(0)->getPosY(), tempUPCpointer->getVertex(0)->getPosZ());
            if(data_type!=DATA_TYPE::starsim){
                queue_of_previous_Mx.emplace_back(tempRPpointer->getTrack(0)->xi(beamMomentum)*tempRPpointer->getTrack(1)->xi(beamMomentum)*510.);
                if(tempRPpointer->getTrack(0)->branch()==WU||tempRPpointer->getTrack(0)->branch()==WD){
                    queue_of_previous_Xi_W.emplace_back(tempRPpointer->getTrack(0)->xi(beamMomentum));
                    queue_of_previous_Xi_E.emplace_back(tempRPpointer->getTrack(1)->xi(beamMomentum));
                } else{
                    queue_of_previous_Xi_W.emplace_back(tempRPpointer->getTrack(1)->xi(beamMomentum));
                    queue_of_previous_Xi_E.emplace_back(tempRPpointer->getTrack(0)->xi(beamMomentum));
                }
            }
            //writing down the number of past events used (removing 1 because there is always the "present" one in the queue)
            insideprocessing.Fill("PastEvents", queue_of_previous_PV_positions.size()-1);

            //################################################################################
            //matching this event (on the back, "last" one, n-1) with previous ones (0 to n-2)
            //################################################################################
            //(to check it, we check the size of a random pair queue, as all of them have the same length)
            for(size_t evt = 0; evt<min(total_events_in_queue, (int)map_of_queue_of_previous_vector_Tracks_positive["Kpi"].size())-1; evt++){
                //checking the difference in vertex position
                TVector3 difference = queue_of_previous_PV_positions.back()-queue_of_previous_PV_positions[evt];
                insideprocessing.Fill("PrimaryVertexPositionDifferenceX", difference.X());
                insideprocessing.Fill("PrimaryVertexPositionDifferenceY", difference.Y());
                insideprocessing.Fill("PrimaryVertexPositionDifferenceZ", difference.Z());
                insideprocessing.Fill("PrimaryVertexPositionDifferenceTotal", difference.Mag());
                //if the difference is bigger than (~3sigma of TPC resolution(3cm)) value of 10cm, we skip this event
                if(fabs(difference.Z())>10){
                    continue;
                }
                //check difference in Mx and xi
                if(data_type!=DATA_TYPE::starsim){
                    double Mx_difference = queue_of_previous_Mx.back()-queue_of_previous_Mx[evt];
                    insideprocessing.Fill("MxDifference", Mx_difference);
                    insideprocessing.Fill("MxDifferenceClose", Mx_difference);
                    double Xi_W_difference = queue_of_previous_Xi_W.back()-queue_of_previous_Xi_W[evt];
                    double Xi_E_difference = queue_of_previous_Xi_E.back()-queue_of_previous_Xi_E[evt];
                    insideprocessing.Fill("XiWDifference", Xi_W_difference);
                    insideprocessing.Fill("XiEDifference", Xi_E_difference);
                    insideprocessing.Fill("XiBothDifference", Xi_W_difference, Xi_E_difference);
                }
                //if the difference is bigger than 1 GeV (arbitrarily chosen), we skip this event
                //currently commented because it did not seem to have much impact, and made comparison to MC difficult
                // if(fabs(Mx_difference)>1.){
                //     continue;
                // }

                //################### MIXED-EVENT DIFFERENT-SIGN ##################

                for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                    //getting all the indentificators out
                    std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                    std::string temp_pair = pairTab[pair_number];

                    //LOOPS
                    //this positive, past negative
                    for(long unsigned int i = 0; i<map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back().size(); i++){
                        for(long unsigned int j = 0; j<map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt].size(); j++){
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back()[i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][j]->getLorentzVector(negative_track, particleMass[pairPID.second]);
                            mass = (positive_track+negative_track).M();
                            eta = (positive_track+negative_track).Eta();
                            pT = (positive_track+negative_track).Pt();
                            efficiency = efficiency_coefficient(0, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back()[i], map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][j], queue_of_previous_PV_positions.back().Z(), queue_of_previous_PV_positions[evt].Z());
                            efficiency_testing(efficiency, 0, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair].back()[i], map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][j], queue_of_previous_PV_positions.back().Z(), queue_of_previous_PV_positions[evt].Z(), "Mixed-event background (current positive)");
                            //filling (general)
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEvent").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventeta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventpT").c_str(), mass, pT, 1./efficiency);
                            //filling (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventClose").c_str(), mass, 1./efficiency);
                            }
                            //end of pairing
                        }
                    }
                    //this negative, past positive
                    for(long unsigned int i = 0; i<map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt].size(); i++){
                        for(long unsigned int j = 0; j<map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back().size(); j++){
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back()[j]->getLorentzVector(negative_track, particleMass[pairPID.second]);
                            mass = (positive_track+negative_track).M();
                            eta = (positive_track+negative_track).Eta();
                            pT = (positive_track+negative_track).Pt();
                            efficiency = efficiency_coefficient(0, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z());
                            efficiency_testing(efficiency, 0, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_negative[temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z(), "Mixed-event background (current negative)");
                            //filling (general)
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEvent").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventeta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventpT").c_str(), mass, pT, 1./efficiency);
                            //filling (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventClose").c_str(), mass, 1./efficiency);
                            }
                            //end of pairing
                        }
                    }
                    //end of particle loops
                }

                //####################### MIXED-EVENT SAME-SIGN ############################

                for(size_t pair_number = 0; pair_number<pairTabWithUnderscores.size(); pair_number++){
                    //getting all the indentificators out
                    std::pair<PARTICLES, PARTICLES> pairPID = pairTabPID[pair_number];
                    std::string temp_pair = pairTab[pair_number];
                    std::string reverse_temp_pair = reversePairAndRemoveUnderscore(pairTabWithUnderscores[pair_number]);
                    //if both particles are different, then we need to have crossover in both directions
                    //i.e. for K+pi+, we need:
                    //current K+   previous pi+
                    //current pi+  previous K+
                    //while for same pairs it would be:
                    //current K+   previous K+
                    //current K+   previous K+
                    //which obviously does not make sense
                    //HOWEVER
                    //this crossover is already handled by having both Kpi and piK pairs to go through:
                    //          [temp_pair][evt]
                    //          [reverse_temp_pair].back()
                    //we switch Kpi -> piK
                    //          [reverse_temp_pair][evt]
                    //          [temp_pair].back()
                    //which is THE SAME as:
                    //          [temp_pair].back()
                    //          [reverse_temp_pair][evt]
                    //because it ultimately does not matter which loop is the inside one and which is the outside one
                    //so the only thing that needs to happen is filling BOTH Kpi and piK histograms

                    //LOOPS
                    //both positive
                    for(long unsigned int i = 0; i<map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt].size(); i++){
                        for(long unsigned int j = 0; j<map_of_queue_of_previous_vector_Tracks_positive[reverse_temp_pair].back().size(); j++){
                            map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i]->getLorentzVector(positive_track, particleMass[pairPID.first]);
                            map_of_queue_of_previous_vector_Tracks_positive[reverse_temp_pair].back()[j]->getLorentzVector(positive_track2, particleMass[pairPID.second]);
                            mass = (positive_track+positive_track2).M();
                            eta = (positive_track+positive_track2).Eta();
                            pT = (positive_track+positive_track2).Pt();
                            efficiency = efficiency_coefficient(2, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_positive[reverse_temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z());
                            efficiency_testing(efficiency, 2, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_positive[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_positive[reverse_temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z(), "Mixed-event same-sign background (positive)");
                            //filling (general)
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSign").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSigneta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSignpT").c_str(), mass, pT, 1./efficiency);
                            if(temp_pair!=reverse_temp_pair){
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSign").c_str(), mass, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSigneta").c_str(), mass, eta, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSignpT").c_str(), mass, pT, 1./efficiency);
                            }
                            //filling (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSignClose").c_str(), mass, 1./efficiency);
                                if(temp_pair!=reverse_temp_pair){
                                    insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSignClose").c_str(), mass, 1./efficiency);
                                }
                            }
                            //end of pairing
                        }
                    }
                    //both negative
                    for(long unsigned int i = 0; i<map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt].size(); i++){
                        for(long unsigned int j = 0; j<map_of_queue_of_previous_vector_Tracks_negative[reverse_temp_pair].back().size(); j++){
                            map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][i]->getLorentzVector(negative_track, particleMass[pairPID.first]);
                            map_of_queue_of_previous_vector_Tracks_negative[reverse_temp_pair].back()[j]->getLorentzVector(negative_track2, particleMass[pairPID.second]);
                            mass = (negative_track+negative_track2).M();
                            eta = (negative_track+negative_track2).Eta();
                            pT = (negative_track+negative_track2).Pt();
                            efficiency = efficiency_coefficient(-2, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_negative[reverse_temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z());
                            efficiency_testing(efficiency, -2, pairTabWithUnderscores[pair_number], map_of_queue_of_previous_vector_Tracks_negative[temp_pair][evt][i], map_of_queue_of_previous_vector_Tracks_negative[reverse_temp_pair].back()[j], queue_of_previous_PV_positions[evt].Z(), queue_of_previous_PV_positions.back().Z(), "Mixed-event same-sign background (negative)");
                            //filling (general)
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSign").c_str(), mass, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSigneta").c_str(), mass, eta, 1./efficiency);
                            insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSignpT").c_str(), mass, pT, 1./efficiency);
                            if(temp_pair!=reverse_temp_pair){
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSign").c_str(), mass, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSigneta").c_str(), mass, eta, 1./efficiency);
                                insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSignpT").c_str(), mass, pT, 1./efficiency);
                            }
                            //filling (specific)
                            if(temp_pair=="Kpi"||temp_pair=="piK"||temp_pair=="KK"){
                                insideprocessing.Fill(("M"+temp_pair+"Chi2BcgMixedEventSameSignClose").c_str(), mass, 1./efficiency);
                                if(temp_pair!=reverse_temp_pair){
                                    insideprocessing.Fill(("M"+reverse_temp_pair+"Chi2BcgMixedEventSameSignClose").c_str(), mass, 1./efficiency);
                                }
                            }
                            //end of pairing
                        }
                    }
                    //end of THE LOOPS
                }
                //end of previous event loop
            }
            //if the recall limit has been reached, we pop the oldest one
            //(to check if its happening, we check the size of a random pair queue, as all of them have the same length)
            if(map_of_queue_of_previous_vector_Tracks_positive["Kpi"].size()>total_events_in_queue){
                for(auto&& temp_pair_no_underscores:pairTab){
                    for(size_t i = 0; i<map_of_queue_of_previous_vector_Tracks_positive[temp_pair_no_underscores].front().size(); i++){
                        delete map_of_queue_of_previous_vector_Tracks_positive[temp_pair_no_underscores].front()[i];
                    }
                    map_of_queue_of_previous_vector_Tracks_positive[temp_pair_no_underscores].pop_front();
                    for(size_t i = 0; i<map_of_queue_of_previous_vector_Tracks_negative[temp_pair_no_underscores].front().size(); i++){
                        delete map_of_queue_of_previous_vector_Tracks_negative[temp_pair_no_underscores].front()[i];
                    }
                    map_of_queue_of_previous_vector_Tracks_negative[temp_pair_no_underscores].pop_front();
                }
                //primary vertex position
                queue_of_previous_PV_positions.pop_front();
            }

            //lambda finish
        }
        return 0;
    };


    TreeProc.Process(myFunction);


    //merging and tidying up
    outsideprocessing.Merge();
    outsideprocessing.GetPointerAfterMerge<TH1D>("Flowchart")->LabelsDeflate();
    std::map<std::string, std::string> bin_names = { { "Kpi", "K^{+}#pi^{-}" },
                                                        { "piK", "K^{-}#pi^{+}" },
                                                        { "ppi", "p^{+}#pi^{-}" },
                                                        { "pip", "p^{-}#pi^{+}" },
                                                        { "KK", "K^{+}K^{-}" },
                                                        { "pipi", "#pi^{+}#pi^{-}" },
                                                        { "pp" , "p^{+}p^{-}" } };
    TAxis* OtherChi2Kpi_axis = outsideprocessing.GetPointerAfterMerge<TH1D>("OtherChi2Kpi")->GetXaxis();
    TAxis* OtherChi2piK_axis = outsideprocessing.GetPointerAfterMerge<TH1D>("OtherChi2piK")->GetXaxis();
    OtherChi2Kpi_axis->SetCanExtend(false);
    OtherChi2piK_axis->SetCanExtend(false);
    for(auto&& temp_pair:pairTab){
        OtherChi2Kpi_axis->SetBinLabel(OtherChi2Kpi_axis->FindBin(temp_pair.c_str()), bin_names[temp_pair].c_str());
        OtherChi2piK_axis->SetBinLabel(OtherChi2piK_axis->FindBin(temp_pair.c_str()), bin_names[temp_pair].c_str());
    }
    //FindBin adds the bin if it is not present - it can be countered either by:
    // - calling LabelsDeflate() after or
    // - setting SetCanExtend(false) before
    outsideprocessing.GetPointerAfterMerge<TH1D>("OtherChi2Kpi")->LabelsDeflate();
    outsideprocessing.GetPointerAfterMerge<TH1D>("OtherChi2piK")->LabelsDeflate();
    for(auto&& temp_pair:pairTab){
        outsideprocessing.GetPointerAfterMerge<TH2D>(("M"+temp_pair+"MothersChi2").c_str())->LabelsDeflate("Y");
    }

    //setting up a tree & output file
    string path = string(argv[0]);
    string outfileName;
    if(outputFolder.find(".root")!=std::string::npos){
        outfileName = outputFolder;
    } else{
        outfileName = outputFolder+"AnaOutput_"+path.substr(path.find_last_of("/\\")+1)+".root";
    }
    cout<<"Created output file "<<outfileName<<endl;
    TFile* outputFileHist = TFile::Open(outfileName.c_str(), "recreate");
    //saving multicore histgrams
    outsideprocessing.SaveToFile(outputFileHist);

    //saving custom THStacks
    TH1D* MKpiChi2NotPions = outsideprocessing.GetPointerAfterMerge<TH1D>("MKpiChi2NotPions").get();
    TH1D* MpiKChi2NotPions = outsideprocessing.GetPointerAfterMerge<TH1D>("MpiKChi2NotPions").get();
    TH1D* MKpiChi2YesPions = outsideprocessing.GetPointerAfterMerge<TH1D>("MKpiChi2YesPions").get();
    TH1D* MpiKChi2YesPions = outsideprocessing.GetPointerAfterMerge<TH1D>("MpiKChi2YesPions").get();
    THStack* PionPairInKpiTest = new THStack("PionPairInKpiTest", (std::string(MKpiChi2NotPions->GetTitle())+";"+std::string(MKpiChi2NotPions->GetXaxis()->GetTitle())+";"+std::string(MKpiChi2NotPions->GetYaxis()->GetTitle())).c_str());
    THStack* PionPairInpiKTest = new THStack("PionPairInpiKTest", (std::string(MpiKChi2NotPions->GetTitle())+";"+std::string(MpiKChi2NotPions->GetXaxis()->GetTitle())+";"+std::string(MpiKChi2NotPions->GetYaxis()->GetTitle())).c_str());
    MKpiChi2NotPions->SetFillColor(kGreen);
    MpiKChi2NotPions->SetFillColor(kGreen);
    MKpiChi2YesPions->SetFillColor(kRed);
    MpiKChi2YesPions->SetFillColor(kRed);
    PionPairInKpiTest->Add(MKpiChi2NotPions);
    PionPairInKpiTest->Add(MKpiChi2YesPions);
    PionPairInpiKTest->Add(MpiKChi2NotPions);
    PionPairInpiKTest->Add(MpiKChi2YesPions);
    PionPairInKpiTest->Write();
    PionPairInpiKTest->Write();

    //saving custom TEfficiency objects
    TEfficiency Kpi_eta_pT_efficiency(*outsideprocessing.GetPointerAfterMerge<TH2D>("Kpi_eta_pT_detected").get(), *outsideprocessing.GetPointerAfterMerge<TH2D>("Kpi_eta_pT_total").get());
    TEfficiency piK_eta_pT_efficiency(*outsideprocessing.GetPointerAfterMerge<TH2D>("piK_eta_pT_detected").get(), *outsideprocessing.GetPointerAfterMerge<TH2D>("piK_eta_pT_total").get());
    TEfficiency KK_eta_pT_efficiency(*outsideprocessing.GetPointerAfterMerge<TH2D>("KK_eta_pT_detected").get(), *outsideprocessing.GetPointerAfterMerge<TH2D>("KK_eta_pT_total").get());
    Kpi_eta_pT_efficiency.SetTitle("K^{*0}(892) geometrical efficiency");
    piK_eta_pT_efficiency.SetTitle("#bar{K}^{*0}(892) geometrical efficiency");
    KK_eta_pT_efficiency.SetTitle("#varphi(1020) geometrical efficiency");
    Kpi_eta_pT_efficiency.Write();
    piK_eta_pT_efficiency.Write();
    KK_eta_pT_efficiency.Write();

    outputFileHist->Close();

    return 0;
}

TFile* getNewestFile(std::string folder, std::string filename){
    //mounting path
    std::string full_path;
    if(folder.find_last_of("/")==folder.length()-1){
        full_path = folder+filename;
    } else{
        full_path = folder+"/"+filename;
    }
    //necessary to expand "~" into /home/adam/ or whatever will it be
    full_path = gSystem->ExpandPathName(full_path.c_str());

    //making file collection
    TFileCollection collection;
    int files_found = collection.Add(full_path.c_str());
    std::string result;
    Long_t id, size, flags, modtime = 0, new_modtime;
    switch(files_found){
    case 0:
        //no files
        printf("Search for %s returned 0 results\n", full_path.c_str());
        return nullptr;
        break;
    case 1:
        //exactly one file
        result = static_cast<TFileInfo*>(collection.GetList()->At(0))->GetCurrentUrl()->GetFile();
        printf("Search for %s returned 1 result:\n%s\n", full_path.c_str(), result.c_str());
        return TFile::Open(result.c_str());
        break;
    default:
        //many files; need to iterate through the file collection
        printf("Search for %s returned %d results:\n", full_path.c_str(), collection.GetList()->GetEntries());
        for(auto&& i:*collection.GetList()){
            gSystem->GetPathInfo(static_cast<TFileInfo*>(i)->GetCurrentUrl()->GetFile(), &id, &size, &flags, &new_modtime);
            printf("%s\n", static_cast<TFileInfo*>(i)->GetCurrentUrl()->GetFile());
            if(modtime<new_modtime){
                modtime = new_modtime;
                result = static_cast<TFileInfo*>(i)->GetCurrentUrl()->GetFile();
            }
        }
        printf("Final result chosen:\n%s\n", result.c_str());
        return TFile::Open(result.c_str());
        break;
    }

    //just in case, the program should NOT be even here
    return nullptr;
}

StEfficiencyCorrector3D* getInitialisedEfficiencyCorrector(std::string folder, CHARGE charge, PARTICLES particle){
    //loading file
    TFile* correction_file = nullptr;
    switch(particle){
    case Pion:
        correction_file = getNewestFile(folder, "SPPion*.root");
        break;
    case Kaon:
        correction_file = getNewestFile(folder, "SPKaon*.root");
        break;
    case Proton:
        correction_file = getNewestFile(folder, "SPProton*.root");
        break;
    default:
        return nullptr;
        break;
    }
    //if file not loaded, return nullptr
    if(correction_file==nullptr)
        return nullptr;
    printf("Successfully loaded efficiency correction file\n");

    //getting efficiency histograms out
    TH3F* TPC_num = nullptr;
    TH3F* TPC_den = nullptr;
    TH3F* TOF_num = nullptr;
    TH3F* TOF_den = nullptr;
    switch(charge){
    case positive:
        TPC_num = (TH3F*)correction_file->Get("h3D_TPC_RecoMatched_P");
        TPC_den = (TH3F*)correction_file->Get("h3D_TPC_True_P");
        TOF_num = (TH3F*)correction_file->Get("h3D_TOF_RecoMatchedWithTOF_P");
        TOF_den = (TH3F*)correction_file->Get("h3D_TOF_RecoMatched_P");
        break;
    case negative:
        TPC_num = (TH3F*)correction_file->Get("h3D_TPC_RecoMatched_N");
        TPC_den = (TH3F*)correction_file->Get("h3D_TPC_True_N");
        TOF_num = (TH3F*)correction_file->Get("h3D_TOF_RecoMatchedWithTOF_N");
        TOF_den = (TH3F*)correction_file->Get("h3D_TOF_RecoMatched_N");
        break;
    default:
        return nullptr;
        break;
    }
    if(TPC_num!=nullptr&&TPC_den!=nullptr&&TOF_num!=nullptr&&TOF_den!=nullptr){
        printf("Successfully loaded histograms\n");
    } else{
        printf("Something went wrong with loading histograms!\n");
        return nullptr;
    }

    //calculating efficiency
    TH3F* tpcEfficiency = (TH3F*)TPC_num->Clone("tpcEfficiency");
    TH3F* tofEfficiency = (TH3F*)TOF_num->Clone("tofEfficiency");

    //binomial division for proper error handling - taken directly from Sneha's example
    tpcEfficiency->Divide(TPC_num, TPC_den, 1, 1, "B");
    tofEfficiency->Divide(TOF_num, TOF_den, 1, 1, "B");

    //setting efficiencies
    StEfficiencyCorrector3D* efficiency_corrector = new StEfficiencyCorrector3D();
    bool cloneHist = true;  // Make internal copy, I guess for when the function goes out of scope?
    switch(particle){
    case Pion:
        efficiency_corrector->setTpcEfficiency(tpcEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::PION, cloneHist);
        efficiency_corrector->setTofEfficiency(tofEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::PION, cloneHist);
        break;
    case Kaon:
        efficiency_corrector->setTpcEfficiency(tpcEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::KAON, cloneHist);
        efficiency_corrector->setTofEfficiency(tofEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::KAON, cloneHist);
        break;
    case Proton:
        efficiency_corrector->setTpcEfficiency(tpcEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::PROTON, cloneHist);
        efficiency_corrector->setTofEfficiency(tofEfficiency, charge==positive ? 1 : -1, StEfficiencyCorrector3D::PROTON, cloneHist);
        break;
    default:
        delete efficiency_corrector;
        return nullptr;
        break;
    }
    printf("Successfully set up efficiencies\n");

    //cleaning up
    //uncommenting it causes segfault because of nullptr somewhere down the line
    // correction_file->Close();
    // delete correction_file;

    return efficiency_corrector;
}

std::pair<PARTICLES, PARTICLES> getPairPID(std::string pair_with_underscore){
    int underscore_position = pair_with_underscore.find("_");
    std::string firstPID = pair_with_underscore.substr(0, underscore_position);
    std::string secondPID = pair_with_underscore.substr(underscore_position+1, pair_with_underscore.size()-1-underscore_position);
    //example:
    //0123
    //K_pi
    //underscore_position: 1
    //first string: from 0, length 1
    //second string: from 2 (1+1), length 2 (4-1-1)
    std::pair<PARTICLES, PARTICLES> output;
    if(firstPID=="pi"){
        output.first = Pion;
    } else if(firstPID=="K"){
        output.first = Kaon;
    } else if(firstPID=="p"){
        output.first = Proton;
    } else{
        output.first = nParticles;
    }
    if(secondPID=="pi"){
        output.second = Pion;
    } else if(secondPID=="K"){
        output.second = Kaon;
    } else if(secondPID=="p"){
        output.second = Proton;
    } else{
        output.second = nParticles;
    }
    return output;
}

StEfficiencyCorrector3D::ParticleType enumPIDTranslator(PARTICLES pid){
    switch(pid){
    case Pion:
        return StEfficiencyCorrector3D::PION;
        break;
    case Kaon:
        return StEfficiencyCorrector3D::KAON;
        break;
    case Proton:
        return StEfficiencyCorrector3D::PROTON;
        break;
    default:
        return StEfficiencyCorrector3D::N_PARTICLES;
        break;
    }
}

std::string reversePair(std::string pair_with_underscore){
    int underscore_position = pair_with_underscore.find("_");
    std::string firstPID = pair_with_underscore.substr(0, underscore_position);
    std::string secondPID = pair_with_underscore.substr(underscore_position+1, pair_with_underscore.size()-1-underscore_position);
    return secondPID+"_"+firstPID;
}

std::string reversePairAndRemoveUnderscore(std::string pair_with_underscore){
    int underscore_position = pair_with_underscore.find("_");
    std::string firstPID = pair_with_underscore.substr(0, underscore_position);
    std::string secondPID = pair_with_underscore.substr(underscore_position+1, pair_with_underscore.size()-1-underscore_position);
    return secondPID+firstPID;
}

bool limitsForParticles(std::string pair_with_underscore, StUPCTrack* track1, StUPCTrack* track2){
    std::pair<PARTICLES, PARTICLES> IDs = getPairPID(pair_with_underscore);

    auto single_particle_limits = [](StUPCTrack* temp_track, PARTICLES temp_id){
        if(temp_track->getCharge()>0){
            switch(temp_id){
            case Pion:
                return temp_track->getPt()>0.2;
                break;
            case Kaon:
                return temp_track->getPt()>0.2;
                break;
            case Proton:
                return temp_track->getPt()>0.2;
                break;
            default:
                return false;
                break;
            }
        } else{
            switch(temp_id){
            case Pion:
                return temp_track->getPt()>0.2;
                break;
            case Kaon:
                return temp_track->getPt()>0.2;
                break;
            case Proton:
                return temp_track->getPt()>0.2;
                break;
            default:
                return false;
                break;
            }
        }
    };

    return single_particle_limits(track1, IDs.first)&&single_particle_limits(track2, IDs.second);
}

TParticle* getMother(StUPCEvent* inputUPCpointer, TParticle* particle1, TParticle* particle2){
    int particle1ProductionVertex = particle1->GetFirstMother();
    int particle2ProductionVertex = particle2->GetFirstMother();
    if(particle1ProductionVertex!=particle2ProductionVertex){
        return nullptr;
    }
    //loop through all MC particles in search of main particle daughters
    for(size_t MC_mother = 0; MC_mother<inputUPCpointer->getNumberOfMCParticles(); MC_mother++){
        //mother and daughter here refer to vertex numbers!!!
        int motherDecayVertex = inputUPCpointer->getMCParticle(MC_mother)->GetFirstDaughter();
        //if we found a daughter (a particle whose production vertex is its mothers' decay vertex) we save its MC container number
        if(motherDecayVertex==particle1ProductionVertex){
            return inputUPCpointer->getMCParticle(MC_mother);
        }
    }
    return nullptr;
}