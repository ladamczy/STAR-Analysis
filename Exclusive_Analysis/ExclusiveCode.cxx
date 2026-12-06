#include "ExclusiveCode.h"


void CheckN1(vector <bool *> vCuts,bool & condition, bool & conditionN1 )
{
    // Loop through all cut flags in the event analysis sequence
    for (int i = 0; i < vCuts.size(); i++ )
    {
     
        if (vCuts[i]!=&condition and *(vCuts[i])==false )
        {
            conditionN1 = false;
            break;
        }
    }
}


void FindProtons(bool isMC, StRPEvent *rpEvt, StUPCEvent *upcEvt, TLorentzVector & protonE, TLorentzVector & protonW)
{
    // Reconstructs the 4-momenta of the forward-scattered East and West protons from Roman Pots (data) or truth kinematics (MC).
    //new and old gives same results , not event a misplaced
    if (isMC == 0)
    {
        // REAL DATA: Extract the two Roman Pot tracks and assign them to East (branch < 2) and West (branch >= 2) stations.
        StUPCRpsTrack *trk = rpEvt->getTrack(0);
        StUPCRpsTrack *trk2 = rpEvt->getTrack(1);
        trk->setEvent(rpEvt);
        trk2->setEvent(rpEvt);

        // Map tracks to East (< 2) and West (>= 2) branches cleanly
        StUPCRpsTrack *trkE = (trk->branch() < 2) ? trk : trk2;
        StUPCRpsTrack *trkW = (trk->branch() < 2) ? trk2 : trk;

        // East Proton (Negative Z direction)
        double pxE = ExclusiveK0K0::BEAM_ENERGY * trkE->thetaRp(0);
        double pyE = ExclusiveK0K0::BEAM_ENERGY * trkE->thetaRp(1);
        double pzE = -sqrt(pow(ExclusiveK0K0::BEAM_ENERGY, 2) - pow(pxE, 2) - pow(pyE, 2) - pow(ExclusiveK0K0::MASS_PROTON, 2));
        protonE.SetPxPyPzE(pxE, pyE, pzE, ExclusiveK0K0::BEAM_ENERGY);

        // West Proton (Positive Z direction)
        double pxW = ExclusiveK0K0::BEAM_ENERGY * trkW->thetaRp(0);
        double pyW = ExclusiveK0K0::BEAM_ENERGY * trkW->thetaRp(1);
        double pzW = sqrt(pow(ExclusiveK0K0::BEAM_ENERGY, 2) - pow(pxW, 2) - pow(pyW, 2) - pow(ExclusiveK0K0::MASS_PROTON, 2));
        protonW.SetPxPyPzE(pxW, pyW, pzW, ExclusiveK0K0::BEAM_ENERGY);
    }    

    else if (isMC == 1)
    {
        // MONTE CARLO: Retrieve the primary generated protons (PDG 2212).
        vector <TParticle*> vProtons;
        TParticle* particle;
        
        for (int i = 0; i < upcEvt->getNumberOfMCParticles(); i++)
        {
            particle = upcEvt->getMCParticle(i);
            if (particle->GetPDG()->PdgCode() == 2212 and particle->GetFirstMother() == 1)
            {
                vProtons.push_back(particle);
            }
        }

        // Apply Gaussian smearing to true MC momenta to simulate detector resolution. 
        // Transverse sigma = 33 MeV/c; Longitudinal sigma = 510 MeV/c.
        double sigma = 0.033;
        double sigmaz = 0.51;
        double px_reco1 = gRandom->Gaus(vProtons[0]->Px(), sigma);
        double py_reco1 = gRandom->Gaus(vProtons[0]->Py(), sigma);
        double pz_reco1 = gRandom->Gaus(vProtons[0]->Pz(), sigmaz);
        protonE.SetXYZM(px_reco1,py_reco1, pz_reco1, ExclusiveK0K0::MASS_PROTON);

        double px_reco2 = gRandom->Gaus(vProtons[1]->Px(), sigma);
        double py_reco2 = gRandom->Gaus(vProtons[1]->Py(), sigma);
        double pz_reco2 = gRandom->Gaus(vProtons[1]->Pz(), sigmaz);
        protonW.SetXYZM(px_reco2,py_reco2, pz_reco2, ExclusiveK0K0::MASS_PROTON);
        
        // Assign smeared 4-momenta to East/West vectors based on the sign of the longitudinal momentum (pz).
        if (pz_reco1 < 0.0)
        {
            protonE.SetXYZM(px_reco1,py_reco1, pz_reco1, ExclusiveK0K0::MASS_PROTON);
            protonW.SetXYZM(px_reco2,py_reco2, pz_reco2, ExclusiveK0K0::MASS_PROTON);
        }

        else
        {
            protonW.SetXYZM(px_reco1,py_reco1, pz_reco1, ExclusiveK0K0::MASS_PROTON);
            protonE.SetXYZM(px_reco2,py_reco2, pz_reco2, ExclusiveK0K0::MASS_PROTON);
        }

        vProtons.clear();
    }

   
}


void SeparateTracks(StUPCEvent *upcEvt, vector <StUPCTrack const*> &tracksWithTofHit, vector <StUPCTrack const*> &tracksWithoutTofHit, bool isMC, TH1D* HistNumWithTofTrakcs,TH1D* HistNumWithoutTofTrakcs)
{
    // 1. Sort tracks based on data type (Data vs MC)
    for (Int_t i = 0; i<upcEvt->getNumberOfTracks(); i++)
    {

        if (isMC == 0)
        {
            if((upcEvt->getTrack(i)->getFlag(StUPCTrack::kTof)) and (upcEvt->getTrack(i)->getFlag(StUPCTrack::kV0)))  
            {
                tracksWithTofHit.push_back(upcEvt->getTrack(i));
            } 
            else
            {
                tracksWithoutTofHit.push_back(upcEvt->getTrack(i));
            }
        }
        // 2. Fill multiplicity histograms (applying BBC cuts exclusively for MC)
        else if (isMC == 1)
        {
            if((upcEvt->getTrack(i)->getFlag(StUPCTrack::kTof)))  
            {
                tracksWithTofHit.push_back(upcEvt->getTrack(i));
            } 
            else
            {
                tracksWithoutTofHit.push_back(upcEvt->getTrack(i));
            } 
        }
    }
        if (isMC == 1)
        {

            
            Int_t BBCLEast = upcEvt->getBBCLargeEast();
            Int_t BBCLWest = upcEvt->getBBCLargeWest();
            // MC specific cut: suppress background by requiring quiet BBCs
            if (tracksWithoutTofHit.size() >= 2 and BBCLWest <= 52 and BBCLEast <= 52.0)
            {
                HistNumWithTofTrakcs->Fill(tracksWithTofHit.size());
                HistNumWithoutTofTrakcs->Fill(tracksWithoutTofHit.size());
            }

        }
        else
        {
            HistNumWithTofTrakcs->Fill(tracksWithTofHit.size());
            HistNumWithoutTofTrakcs->Fill(tracksWithoutTofHit.size());

        }
}


bool ValidNumberOfTofTracks(vector <int> vNums, vector <StUPCTrack const*>  tracksWithTofHit , vector <StUPCTrack const*>  tracksWithoutTofHit,vector<TH1D *>&HistPtPionWithTof,vector<TH1D *>&HistPtPionWithoutTof, vector<TH1D *>& HistEtaPionWithTof, vector<TH1D *> &HistEtaPionWithoutTof, vector<TH1D *>& HistNfitPionWithTof,vector<TH1D *>  &HistNfitPionWithoutTof  )
{
    
    bool isValidNumberOfTofMatchedTracks = false;
    for (int i = 0; i < vNums.size(); i++)
    {

        if (vNums[i]!=6)
        {
            if (tracksWithTofHit.size() == vNums[i])
            {
                isValidNumberOfTofMatchedTracks = true;
            }
        }
        else
        {
            if (tracksWithTofHit.size() >= vNums[i])
            {
                isValidNumberOfTofMatchedTracks = true;
            }
        }     
    }


     if (isValidNumberOfTofMatchedTracks == true)
    {
      
        int histInd = tracksWithTofHit.size()-2;
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {            
            HistPtPionWithTof[histInd]->Fill( tracksWithTofHit[i]->getPt());
            HistEtaPionWithTof[histInd]->Fill( tracksWithTofHit[i]->getEta());
            HistNfitPionWithTof[histInd]->Fill( tracksWithTofHit[i]->getNhitsFit());           
        }

        for (int i = 0; i < tracksWithoutTofHit.size(); i++)
        {            
            HistPtPionWithoutTof[histInd]->Fill( tracksWithoutTofHit[i]->getPt());
            HistEtaPionWithoutTof[histInd]->Fill( tracksWithoutTofHit[i]->getEta());
            HistNfitPionWithoutTof[histInd]->Fill( tracksWithoutTofHit[i]->getNhitsFit());           
        }
    }
    return isValidNumberOfTofMatchedTracks;
}


bool AreTofTracksGood(vector <StUPCTrack const*>  &tracksWithTofHit)
{
    bool flag = true;
    int num6 = 0;
    int num5 = 0;
    int num4 = 0;




    if (tracksWithTofHit.size() == 5)
    {    
        vector <int> index;
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {   
            StUPCTrack const* tempTrack = tracksWithTofHit[i];
            if (abs(tempTrack->getEta()) <= ExclusiveK0K0::PION_ETA and tempTrack->getPt() >= ExclusiveK0K0::PION_PT and tempTrack->getNhitsFit() >= ExclusiveK0K0::N_FIT)
            {
                num5+=1;
            }

            else
            {
                index.push_back(i);
            }
        }
 
        if (index.size() != 0)
        {
            for (int i = index.size()-1; i >=0; i--)
            {
                int ind = index[i];
                tracksWithTofHit.erase(tracksWithTofHit.begin()+ind);
            }  
        }
        
        if (num5 < 3)
        {       
            flag = false;
        }
        return flag;
    }

    if (tracksWithTofHit.size() == 4)
    {    
        vector <int> index;
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {   
            StUPCTrack const* tempTrack = tracksWithTofHit[i];
            if (abs(tempTrack->getEta()) <= ExclusiveK0K0::PION_ETA and tempTrack->getPt() >= ExclusiveK0K0::PION_PT and tempTrack->getNhitsFit() >= ExclusiveK0K0::N_FIT)
            {
                num4+=1;
            }

            else
            {
                index.push_back(i);
            }
        }
 
        if (index.size() != 0)
        {
            for (int i = index.size()-1; i >=0; i--)
            {
                int ind = index[i];
                tracksWithTofHit.erase(tracksWithTofHit.begin()+ind);
            }  
        }

        if (num4 < 3)
        {       
            flag = false;
        }
        return flag;
    }

    else  if (tracksWithTofHit.size() == 3 or tracksWithTofHit.size() == 2 )
    {
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {
            StUPCTrack const* tempTrack = tracksWithTofHit[i];  
            if (abs(tempTrack->getEta()) > ExclusiveK0K0::PION_ETA or tempTrack->getPt() < ExclusiveK0K0::PION_PT or tempTrack->getNhitsFit() < ExclusiveK0K0::N_FIT)
            {
                flag = false;
            }
        }
        return flag;
    }

    else
    {    
        vector <int> index;
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {   
            StUPCTrack const* tempTrack = tracksWithTofHit[i];
            if (abs(tempTrack->getEta()) <= ExclusiveK0K0::PION_ETA and tempTrack->getPt() >= ExclusiveK0K0::PION_PT and tempTrack->getNhitsFit() >= ExclusiveK0K0::N_FIT)
            {
                num6+=1;
            }

            else
            {
                index.push_back(i);
            }
        }
 
        if (index.size() != 0)
        {
            for (int i = index.size()-1; i >=0; i--)
            {
                int ind = index[i];
                tracksWithTofHit.erase(tracksWithTofHit.begin()+ind);
            }  
        }
        
    
        if (num6 < 3)
        {       
            flag = false;
        }

        if (num6>5)
        {
            flag = false;
        }
        return flag;
    }
}


bool FindTracks( vector <StUPCTrack const*> &tracksWithTofHit, vector <StUPCTrack const*> &tracksWithoutTofHit, vector <StUPCTrack const*> &goodTracksWithoutTofHit)
{
    bool flag = false;
    int sumCharge = 0;

    if (tracksWithTofHit.size() == 5)
    {
        for (int i =0; i < tracksWithTofHit.size(); i++)
        {
            sumCharge+=(tracksWithTofHit[i]->getCharge());
        }

        if (sumCharge == 1 or sumCharge == -1)
        {
            flag = true;
        }
    }

    if (tracksWithTofHit.size() == 4)
    {	
        for (unsigned long int i = 0; i < tracksWithTofHit.size(); i++)
        {
           
            sumCharge+=(tracksWithTofHit[i]->getCharge());
        }

        if (sumCharge == 0)  
        {
            flag = true;
        }
    }

    else if (tracksWithTofHit.size() == 3)
    {
        sumCharge = tracksWithTofHit[0]->getCharge() + tracksWithTofHit[1]->getCharge() + tracksWithTofHit[2]->getCharge();    
       
        for (int i = 0; i < tracksWithoutTofHit.size(); i++)
        {
            if (tracksWithoutTofHit[i]->getCharge() == sumCharge*(-1) and abs(tracksWithoutTofHit[i]->getEta()) <= ExclusiveK0K0::PION_ETA and  tracksWithoutTofHit[i]->getPt() >= ExclusiveK0K0::PION_PT and tracksWithoutTofHit[i]->getNhitsFit() >= ExclusiveK0K0::N_FIT)// and tracksWithoutTofHit[i]->getNhitsDEdx() >= 15)
            {
                goodTracksWithoutTofHit.push_back(tracksWithoutTofHit[i]);     
            }
        }
        
        if (goodTracksWithoutTofHit.size() != 0) 
        {
            flag = true;
        }
    }


    else if (tracksWithTofHit.size() == 2)
    {
        sumCharge = tracksWithTofHit[0]->getCharge() + tracksWithTofHit[1]->getCharge();   
        if (sumCharge == 2 or sumCharge == -2)
        {
            for (int i = 0; i < tracksWithoutTofHit.size(); i++)
            {
                if (tracksWithoutTofHit[i]->getCharge() == int(sumCharge/(-2)) and abs(tracksWithoutTofHit[i]->getEta()) <= ExclusiveK0K0::PION_ETA and  tracksWithoutTofHit[i]->getPt() >= ExclusiveK0K0::PION_PT  and tracksWithoutTofHit[i]->getNhitsFit() >= ExclusiveK0K0::N_FIT)// and tracksWithoutTofHit[i]->getNhitsDEdx() >= 15)
                {
                    goodTracksWithoutTofHit.push_back(tracksWithoutTofHit[i]);     
                }
            }

            if (goodTracksWithoutTofHit.size() > 1) 
            {
                flag = true;
            }
        }

        else if (sumCharge == 0)
        {
            int sumFlag1 = 0;
            int sumFlag2 = 0;
            for (int i = 0; i < tracksWithoutTofHit.size(); i++)
            {
                if (tracksWithoutTofHit[i]->getCharge() == 1  and abs(tracksWithoutTofHit[i]->getEta()) <= ExclusiveK0K0::PION_ETA and  tracksWithoutTofHit[i]->getPt() >= ExclusiveK0K0::PION_PT  and tracksWithoutTofHit[i]->getNhitsFit() >= ExclusiveK0K0::N_FIT)
                {
                    goodTracksWithoutTofHit.push_back(tracksWithoutTofHit[i]);    
                    sumFlag1+=1;
                }
                else if (tracksWithoutTofHit[i]->getCharge() == -1 and  abs(tracksWithoutTofHit[i]->getEta()) <= ExclusiveK0K0::PION_ETA and tracksWithoutTofHit[i]->getPt() >= ExclusiveK0K0::PION_PT  and tracksWithoutTofHit[i]->getNhitsFit() >= ExclusiveK0K0::N_FIT)
                {
                    goodTracksWithoutTofHit.push_back(tracksWithoutTofHit[i]);     
                    sumFlag2+=1;
                }
            }
            if (sumFlag1!=0 and sumFlag2!=0)
            {
                flag = true;
            }
        }
    }
    return flag;
}


void FillProtons(double protonSignsY, TH1D*HistProtonsSameSide, TH1D*HistProtonsOppositeSide, int iCutFlow)
{
    if (protonSignsY >= 0.0)
    {
        HistProtonsSameSide->Fill(iCutFlow);
    }
    else 
    {
       HistProtonsOppositeSide->Fill(iCutFlow);      
    }
}


void GetBeamPar(StUPCEvent *upcEvt, double * beamPar, bool isMC)
{

 
    if (isMC == 0)
    {    
        beamPar[0] = upcEvt->getBeamXPosition();
        beamPar[1] = upcEvt->getBeamYPosition();
        beamPar[2] = upcEvt->getBeamXSlope();
        beamPar[3] = upcEvt->getBeamYSlope();
    }

    else
    {
        beamPar[0] = 0.0;
        beamPar[1] = 0.0;
        beamPar[2] = 0.0;
        beamPar[3] = 0.0;
    }

}


bool FindProtonsAndPions(StUPCEvent *upcEvt, vector <StUPCTrack const*> &tracksWithTofHit,  vector <StUPCTrack const*> &goodTracksWithoutTofHit,vector <StUPCTrack const*> &  vFinalProtons, vector <StUPCTrack const*> & vFinalPions, double * beamPar)
{
    bool flag = true;

  
    if (tracksWithTofHit.size() == 4)
    {
       
        vector <StUPCTrack const *> vProtons2Sigma;
        vector <StUPCTrack const *> vPions3Sigma;
        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {

            StUPCTrack const * track = tracksWithTofHit[i];
            float sigmaProton = track->getNSigmasTPCProton();
            float sigmaPion = track->getNSigmasTPCPion();
            if (abs(sigmaProton) < 2.0)
            {
                vProtons2Sigma.push_back(track);
            }

            else if (abs(sigmaPion) < 3.0)
            {
                 vPions3Sigma.push_back(track);
            }
        }
   
        if (vProtons2Sigma.size() < 2) {flag = false; return flag;}

        else if (vProtons2Sigma.size() == 2)
        {
            if ( (vProtons2Sigma[0]->getCharge()+ vProtons2Sigma[1]->getCharge()) != 0 ) {flag = false; return flag;}

            if (vPions3Sigma.size() < 2 ) {flag = false; return flag;}
            else if ( (vPions3Sigma[0]->getCharge() +vPions3Sigma[1]->getCharge())!=0 ){flag = false; return flag;}

            vFinalPions.push_back(vPions3Sigma[0]);vFinalPions.push_back(vPions3Sigma[1]);
            vFinalProtons.push_back(vProtons2Sigma[0]);vFinalProtons.push_back(vProtons2Sigma[1]);
        }

        else if (vProtons2Sigma.size() == 3)
        {   
            // the loop populating protonsPionSign and protonsNoPionSign
            if (vPions3Sigma.size() == 0) {flag = false; return flag;}
    
            double pionCharge = vPions3Sigma[0]->getCharge();
            vector <StUPCTrack const *> protonsPionSign;
            vector <StUPCTrack const *> protonsNoPionSign;
            // Populate the vectors first
            for (int i = 0; i < vProtons2Sigma.size(); i++)
            {
                if (vProtons2Sigma[i]->getCharge() == pionCharge )
                {
                    protonsPionSign.push_back(vProtons2Sigma[i]);
                }
                else
                {
                    protonsNoPionSign.push_back(vProtons2Sigma[i]);
                }
            }

            // Now check their sizes after they are populated
            if (protonsPionSign.empty() || protonsNoPionSign.size() < 2) {
                flag = false; return flag;
            }

            vector <StUPCTrack const *> protonsNoPionSignThatCanBeAlsoPion;
            for (int i = 0; i < protonsNoPionSign.size(); i++)
            {
                float sigmaPion = protonsNoPionSign[i]->getNSigmasTPCPion();
                if (abs(sigmaPion) < 3.0)
                {
                    protonsNoPionSignThatCanBeAlsoPion.push_back(protonsNoPionSign[i]);
                }
            }

            if (protonsNoPionSignThatCanBeAlsoPion.size() == 0) {flag = false; return flag;}
            else if (protonsNoPionSignThatCanBeAlsoPion.size() == 1)
            {
                if (protonsNoPionSign[0] == protonsNoPionSignThatCanBeAlsoPion[0])
                {
                    vFinalPions.push_back(vPions3Sigma[0]);  vFinalPions.push_back(protonsNoPionSign[0]);
             
                    vFinalProtons.push_back(protonsPionSign[0]);  vFinalProtons.push_back(protonsNoPionSign[1]);
                    
                }
                else
                {
                    vFinalPions.push_back(vPions3Sigma[0]);  vFinalPions.push_back(protonsNoPionSign[1]);
                    vFinalProtons.push_back(protonsPionSign[0]);  vFinalProtons.push_back(protonsNoPionSign[0]);
                }   
            }
        
            else if (protonsNoPionSignThatCanBeAlsoPion.size() == 2)
            {
                TVector3 const tryVec(0,0,0);
                StUPCV0 lVecKaonComb1a(vPions3Sigma[0], protonsNoPionSign[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb1b(protonsNoPionSign[0], protonsPionSign[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);

                StUPCV0 lVecKaonComb2a(vPions3Sigma[0], protonsNoPionSign[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb2b(protonsNoPionSign[1], protonsPionSign[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
            
                double  distSumSquaredComb1 = sqrt(pow((lVecKaonComb1a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb1b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));
                double  distSumSquaredComb2 = sqrt(pow((lVecKaonComb2a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb2b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));

                if (distSumSquaredComb1 < distSumSquaredComb2)
                {
                    vFinalPions.push_back(vPions3Sigma[0]);
                    vFinalPions.push_back(protonsNoPionSign[0]);
                    vFinalProtons.push_back(protonsNoPionSign[1]);
                    vFinalProtons.push_back(protonsPionSign[0]);                  
                }
                else
                {
                    vFinalPions.push_back(vPions3Sigma[0]);
                    vFinalPions.push_back(protonsNoPionSign[1]);
                    vFinalProtons.push_back(protonsNoPionSign[0]);
                    vFinalProtons.push_back(protonsPionSign[0]);                    
                }
            }

            else
            {
                flag = false;
                return flag;
            }
        }
        
        else
        {
            vector <StUPCTrack const *> vProtons2SigmaThatCanBeAlsoPion;
            vector <StUPCTrack const *> vProtons2SigmaThatCanNotBeAlsoPion;
            for (int i = 0; i < vProtons2Sigma.size(); i++)
            {
                float sigmaPion = vProtons2Sigma[i]->getNSigmasTPCPion();
                if (abs(sigmaPion) < 3.0)
                {
                    vProtons2SigmaThatCanBeAlsoPion.push_back(vProtons2Sigma[i]);
                }
                else
                {
                    vProtons2SigmaThatCanNotBeAlsoPion.push_back(vProtons2Sigma[i]);
                }

            }

            if (vProtons2SigmaThatCanBeAlsoPion.size() < 2)  {flag = false; return flag;}
            else if (vProtons2SigmaThatCanBeAlsoPion.size() == 2)
            {
                if ((vProtons2SigmaThatCanBeAlsoPion[0]->getCharge() + vProtons2SigmaThatCanBeAlsoPion[1]->getCharge() ) !=0) {flag = false; return flag;}
                
                TVector3 const tryVec(0,0,0);
                StUPCV0 lVecKaonComb1a(vProtons2SigmaThatCanBeAlsoPion[0], vProtons2SigmaThatCanNotBeAlsoPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb1b(vProtons2SigmaThatCanBeAlsoPion[1], vProtons2SigmaThatCanNotBeAlsoPion[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);

                StUPCV0 lVecKaonComb2a(vProtons2SigmaThatCanBeAlsoPion[0], vProtons2SigmaThatCanNotBeAlsoPion[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb2b(vProtons2SigmaThatCanBeAlsoPion[1], vProtons2SigmaThatCanNotBeAlsoPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
            
                double  distSumSquaredComb1 = sqrt(pow((lVecKaonComb1a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb1b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));
                double  distSumSquaredComb2 = sqrt(pow((lVecKaonComb2a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb2b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));

                if (distSumSquaredComb1 < distSumSquaredComb2)
                {
                    vFinalPions.push_back(vProtons2SigmaThatCanBeAlsoPion[0]);
                    vFinalPions.push_back(vProtons2SigmaThatCanBeAlsoPion[1]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[0]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[1]);                  
                }
                else
                {
                    vFinalPions.push_back(vProtons2SigmaThatCanBeAlsoPion[0]);
                    vFinalPions.push_back(vProtons2SigmaThatCanBeAlsoPion[1]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[1]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[0]);                    
                }
            }     

            else if (vProtons2SigmaThatCanBeAlsoPion.size() == 3)
            {
                double protonCharge = vProtons2SigmaThatCanNotBeAlsoPion[0]->getCharge();
                vector <StUPCTrack const *> pionsProtonCharge;
                vector <StUPCTrack const *> pionsNoProtonCharge;
                
                for (int i = 0; i < vProtons2SigmaThatCanBeAlsoPion.size(); i++)
                {
                    if (vProtons2SigmaThatCanBeAlsoPion[i]->getCharge() == protonCharge )
                    {
                        pionsProtonCharge.push_back(vProtons2SigmaThatCanBeAlsoPion[i]);
                    }
                    else
                    {
                        pionsNoProtonCharge.push_back(vProtons2SigmaThatCanBeAlsoPion[i]);
                    }
                }

                if (pionsProtonCharge.empty() || pionsNoProtonCharge.size() < 2) {
                    flag = false; return flag;
                }

                TVector3 const tryVec(0,0,0);
                StUPCV0 lVecKaonComb1a(pionsNoProtonCharge[0], vProtons2SigmaThatCanNotBeAlsoPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb1b(pionsProtonCharge[0], pionsNoProtonCharge[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);

                StUPCV0 lVecKaonComb2a(pionsNoProtonCharge[1], vProtons2SigmaThatCanNotBeAlsoPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb2b(pionsProtonCharge[0], pionsNoProtonCharge[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
            
                double  distSumSquaredComb1 = sqrt(pow((lVecKaonComb1a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb1b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));
                double  distSumSquaredComb2 = sqrt(pow((lVecKaonComb2a.m()-ExclusiveK0K0::MASS_LAMBDA), 2) + pow((lVecKaonComb2b.m()-ExclusiveK0K0::MASS_LAMBDA), 2));

                if (distSumSquaredComb1 < distSumSquaredComb2)
                {
                    vFinalPions.push_back(pionsNoProtonCharge[0]);
                    vFinalPions.push_back(pionsProtonCharge[0]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[0]);
                    vFinalProtons.push_back(pionsNoProtonCharge[1]);                  
                }
                else
                {
                    vFinalPions.push_back(pionsNoProtonCharge[1]);
                    vFinalPions.push_back(pionsProtonCharge[0]);
                    vFinalProtons.push_back(vProtons2SigmaThatCanNotBeAlsoPion[0]);
                    vFinalProtons.push_back(pionsNoProtonCharge[0]);                    
                }            
            }

            else
            {
                flag = false;
                return flag; 
            }

        }

            
    }

    else if (tracksWithTofHit.size() == 3)
    {
      
        vector <StUPCTrack const *> vProtons2Sigma_TOF;
        vector <StUPCTrack const *> vProtons2SigmaThatCanBePions_TOF;
        vector <StUPCTrack const *> vProtons2SigmaThatCanNOTBePions_TOF;        
        vector <StUPCTrack const *> vPions3Sigma_TOF;

        vector <StUPCTrack const *> vProtons2Sigma_NOTOF;
        vector <StUPCTrack const *> vProtons2SigmaThatCanBePions_NOTOF;
        vector <StUPCTrack const *> vPions3Sigma_NOTOF;

        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {
            StUPCTrack const * track = tracksWithTofHit[i];
            double sigmaProton = track->getNSigmasTPCProton();
            double sigmaPion = track->getNSigmasTPCPion();
            if (abs(sigmaProton)<2.0)
            {
                vProtons2Sigma_TOF.push_back(track);
                if (abs(sigmaPion) < 3.0)
                {
                   vProtons2SigmaThatCanBePions_TOF.push_back(track);
                }
                else
                {
                    vProtons2SigmaThatCanNOTBePions_TOF.push_back(track);
                }
            }
             else if (abs(sigmaPion) < 3.0)
            {
                vPions3Sigma_TOF.push_back(track);
            }
        }

        for (int i = 0; i < goodTracksWithoutTofHit.size(); i++)
        {
            StUPCTrack const * track = goodTracksWithoutTofHit[i];
            double sigmaProton = track->getNSigmasTPCProton();
            double sigmaPion = track->getNSigmasTPCPion();
            if (abs(sigmaProton)<2.0)
            {
                vProtons2Sigma_NOTOF.push_back(track);
                if (abs(sigmaPion) < 3.0)
                {
                   vProtons2SigmaThatCanBePions_NOTOF.push_back(track);
                   vPions3Sigma_NOTOF.push_back(track);
                }
            }
            else if (abs(sigmaPion) < 3.0)
            {
                vPions3Sigma_NOTOF.push_back(track);
            }
        }
      

        if (vProtons2Sigma_TOF.size() == 0) {flag = false; return flag;}
        if (vProtons2Sigma_TOF.size() == 1)
        {
       
        
            if (vPions3Sigma_TOF.size() != 2) {flag = false; return flag;} 
            if (vPions3Sigma_TOF[0]->getCharge() + vPions3Sigma_TOF[1]->getCharge() != 0 ) {flag = false; return flag;} 
            //
            int indexOtherPion;

            if (vProtons2Sigma_TOF[0]->getCharge() != vPions3Sigma_TOF[0]->getCharge()) 
            {
                vFinalProtons.push_back(vProtons2Sigma_TOF[0]);
                vFinalPions.push_back(vPions3Sigma_TOF[0]);
                indexOtherPion = 1;
            }
            else
            {   
                vFinalProtons.push_back(vProtons2Sigma_TOF[0]);
                vFinalPions.push_back(vPions3Sigma_TOF[1]);
                indexOtherPion = 0;              
            }

            if (vProtons2Sigma_NOTOF.size() == 0)  {flag = false; return flag;} // if there are not tracks w/o TOF that can be Protons
          
            StUPCTrack const * otherPion = vPions3Sigma_TOF[indexOtherPion];
            int chargeOtherPion = otherPion->getCharge();
            vector <StUPCTrack const*> protonsOppoisteToPion_NOTOF;
        
            for (int i = 0; i < vProtons2Sigma_NOTOF.size(); i++ )
            {
                StUPCTrack const * track = vProtons2Sigma_NOTOF[i];
                if (track->getCharge()!=chargeOtherPion ) 
                {
                    protonsOppoisteToPion_NOTOF.push_back(track);
                }
            }

            if (protonsOppoisteToPion_NOTOF.size() == 0 )  {flag = false; return flag;} 
            vector <double> masses;
            TVector3 const tryVec(0,0,0);
            for (int i = 0; i < protonsOppoisteToPion_NOTOF.size(); i++)
            {
                StUPCV0 lambda(otherPion, protonsOppoisteToPion_NOTOF[i], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                masses.push_back( abs(lambda.m() -ExclusiveK0K0::MASS_LAMBDA ));
            }

            auto minElement = std::min_element(masses.begin(), masses.end());
            int minIndex = std::distance(masses.begin(), minElement);
        
            vFinalProtons.push_back(protonsOppoisteToPion_NOTOF[minIndex]);
            vFinalPions.push_back(otherPion);
        }

        else if(vProtons2Sigma_TOF.size() == 2)
        {
            int sumProtonCharge = vProtons2Sigma_TOF[0]->getCharge() + vProtons2Sigma_TOF[1]->getCharge();

            // 
            if (sumProtonCharge == 0)
            {
                if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;} //
                int chargePion = vPions3Sigma_TOF[0]->getCharge();
                int indexOtherProton;
                if (chargePion != vProtons2Sigma_TOF[0]->getCharge())
                {
                    indexOtherProton = 1;
                    vFinalProtons.push_back(vProtons2Sigma_TOF[0]);
                    vFinalPions.push_back(vPions3Sigma_TOF[0]);
                }
                else
                {
                    indexOtherProton = 0;
                    vFinalProtons.push_back(vProtons2Sigma_TOF[1]);
                    vFinalPions.push_back(vPions3Sigma_TOF[0]);
                }

                StUPCTrack const * otherProton = vProtons2Sigma_TOF[indexOtherProton];
                vector <StUPCTrack const *> pionsOppositeToProton_NOTOF;
                for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                {   
                    StUPCTrack const * track = vPions3Sigma_NOTOF[i];
                    if (otherProton->getCharge() != track->getCharge() )
                    {
                        pionsOppositeToProton_NOTOF.push_back(track);
                    }
                }

                if (pionsOppositeToProton_NOTOF.size() == 0 ) {flag = false; return flag;} 

                vector <double> masses;
                TVector3 const tryVec(0,0,0);
                for (int i = 0; i < pionsOppositeToProton_NOTOF.size(); i++)
                {
                    StUPCV0 lambda(pionsOppositeToProton_NOTOF[i], otherProton, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    masses.push_back(abs(lambda.m()-ExclusiveK0K0::MASS_LAMBDA));
                }

                auto minElement = std::min_element(masses.begin(), masses.end());
                int minIndex = std::distance(masses.begin(), minElement);

                vFinalPions.push_back(pionsOppositeToProton_NOTOF[minIndex]);
                vFinalProtons.push_back(otherProton);           
            }
            
            else  // p
            {   
                if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;} // 
                else if (vProtons2SigmaThatCanBePions_TOF.size() == 1) // 
                {
                    StUPCTrack const * protonThatCanBePion = vProtons2SigmaThatCanBePions_TOF[0];
                    StUPCTrack const * protonThatCanNOTBePion = vProtons2SigmaThatCanNOTBePions_TOF[0];        
                    if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;}  // 
                    StUPCTrack const * pion = vPions3Sigma_TOF[0];
                    vFinalPions.push_back(pion); 
                    vFinalProtons.push_back(protonThatCanNOTBePion); 
                    
                    if (vProtons2Sigma_NOTOF.size() == 0)   {flag = false; return flag;}       

                    vector <StUPCTrack const *> protonsOppositeSignToPPion;
                    for (int i = 0; i <vProtons2Sigma_NOTOF.size(); i++)
                    {
                        StUPCTrack const * track = vProtons2Sigma_NOTOF[i];
                        if (track->getCharge()!=protonThatCanBePion->getCharge())
                        {
                            protonsOppositeSignToPPion.push_back(track);
                        }
                    }

                    if (protonsOppositeSignToPPion.size() == 0) {flag = false; return flag;} // 
                    vector <double> masses;
                    TVector3 const tryVec(0,0,0);
                    for (int i = 0; i < protonsOppositeSignToPPion.size(); i++)
                    {
                        StUPCV0 lambda(protonThatCanBePion, protonsOppositeSignToPPion[i], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                        masses.push_back(abs(lambda.m()-ExclusiveK0K0::MASS_LAMBDA));
                    }

                    auto minElement = std::min_element(masses.begin(), masses.end());
                    int minIndex = std::distance(masses.begin(), minElement);
                    vFinalPions.push_back(protonThatCanBePion);
                    vFinalProtons.push_back(protonsOppositeSignToPPion[minIndex]);                    
                }   

                else if (vProtons2SigmaThatCanBePions_TOF.size() == 2) //        
                {
                    
          
                    if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;} // 

                    StUPCTrack const * pion = vPions3Sigma_TOF[0];
                    TVector3 const tryVec(0,0,0);
                    StUPCV0 lambda1(pion, vProtons2SigmaThatCanBePions_TOF[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    StUPCV0 lambda2(pion, vProtons2SigmaThatCanBePions_TOF[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    
                    int indexOtherPP;
                    if( abs(lambda1.m()-ExclusiveK0K0::MASS_LAMBDA) < abs(lambda2.m()-ExclusiveK0K0::MASS_LAMBDA)  )
                    {
                        vFinalProtons.push_back(vProtons2SigmaThatCanBePions_TOF[0]);
                        vFinalPions.push_back(pion);
                        indexOtherPP = 1;
                    }
                    else
                    {
                        vFinalPions.push_back(pion);
                        vFinalProtons.push_back(vProtons2SigmaThatCanBePions_TOF[1]);
                        indexOtherPP = 0;
                    }
                        

                    StUPCTrack const * otherPP = vProtons2SigmaThatCanBePions_TOF[indexOtherPP];
                    vector <StUPCTrack const *> vOtherProtons;  vector <StUPCTrack const *> vOtherPions;

                   
                    for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                    {
                        if (vPions3Sigma_NOTOF[i]->getCharge() != otherPP->getCharge() )
                        {
                            vOtherPions.push_back(vPions3Sigma_NOTOF[i]) ;
                        }
                    }

                    for (int i = 0; i < vProtons2Sigma_NOTOF.size(); i++)
                    {
                        if (vProtons2Sigma_NOTOF[i]->getCharge() != otherPP->getCharge() )
                        {
                            vOtherProtons.push_back(vProtons2Sigma_NOTOF[i]) ;
                        }
                    }

                 
                    if (vOtherProtons.size() == 0 and vOtherPions.size() == 0)   {flag = false; return flag;}// 

                    if (vOtherProtons.size() != 0 and vOtherPions.size() != 0)
                    {
                        vector <double> massesPions;
                        vector <double> massesProtons;   
                        for (int i = 0; i < vOtherPions.size(); i++)
                        {
                            StUPCTrack const * track = vOtherPions[i];
                            StUPCV0 lambda1(track, otherPP, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            massesPions.push_back(  abs(lambda1.m() - ExclusiveK0K0::MASS_LAMBDA)  );
                        }
                        for (int i = 0; i < vOtherProtons.size(); i++)
                        {
                            StUPCTrack const * track = vOtherProtons[i];
                            StUPCV0 lambda2(otherPP, track, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            massesProtons.push_back(  abs(lambda2.m() - ExclusiveK0K0::MASS_LAMBDA)  );
                        }
                      
                        auto minElementPion = std::min_element(massesPions.begin(), massesPions.end());
                        int minIndexPion = std::distance(massesPions.begin(), minElementPion);

                        auto minElementProton = std::min_element(massesProtons.begin(), massesProtons.end());
                        int minIndexProton = std::distance(massesProtons.begin(), minElementProton);

                        if (massesProtons[minIndexProton] < massesPions[minIndexPion] )
                        {
                            // Proton hypothesis is a better match
                            vFinalPions.push_back(otherPP);
                            vFinalProtons.push_back(vOtherProtons[minIndexProton]);
                        }
                        else
                        {
                            // Pion hypothesis is a better match
                            vFinalPions.push_back(vOtherPions[minIndexPion]);
                            vFinalProtons.push_back(otherPP);
                        }
                     
                    }

                    else if (vOtherPions.size() != 0)
                    {
                        vector <double> massesPions;
                        for (int i = 0; i < vOtherPions.size(); i++)
                        {
                            StUPCTrack const * track = vOtherPions[i];
                            StUPCV0 lambda1(track, otherPP, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            massesPions.push_back(  abs(lambda1.m() - ExclusiveK0K0::MASS_LAMBDA)  );
                        }
                        auto minElementPion = std::min_element(massesPions.begin(), massesPions.end());
                        int minIndexPion = std::distance(massesPions.begin(), minElementPion);
                        vFinalProtons.push_back(otherPP);
                        vFinalPions.push_back(vOtherPions[minIndexPion]);
                    }

                    else if (vOtherProtons.size() != 0)
                    {  vector <double> massesProtons;   
                        for (int i = 0; i < vOtherProtons.size(); i++)
                        {
                            StUPCTrack const * track =  vOtherProtons[i];
                            StUPCV0 lambda2(otherPP, track, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            massesProtons.push_back(  abs(lambda2.m() - ExclusiveK0K0::MASS_LAMBDA)  );
                        }
                        auto minElementProton = std::min_element(massesProtons.begin(), massesProtons.end());
                        int minIndexProton = std::distance(massesProtons.begin(), minElementProton);
                        vFinalPions.push_back(otherPP);
                        vFinalProtons.push_back(vOtherProtons[minIndexProton]);
                    }
                    
                }
                
            } // 
        }

        else if (vProtons2Sigma_TOF.size() == 3)
        {   
           
        
            //
            if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;}
            int sumCharge = vProtons2Sigma_TOF[0]->getCharge() +  vProtons2Sigma_TOF[1]->getCharge() +  vProtons2Sigma_TOF[2]->getCharge();
            if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;}

            else if (vProtons2SigmaThatCanBePions_TOF.size() == 1)
            {
                StUPCTrack const * pion = vProtons2SigmaThatCanBePions_TOF[0];
                StUPCTrack const * proton1 = vProtons2SigmaThatCanNOTBePions_TOF[0];
                StUPCTrack const * proton2 = vProtons2SigmaThatCanNOTBePions_TOF[1];
                                
                int sumCharge = pion->getCharge() + proton1->getCharge() + proton2->getCharge();


                 if (pion->getCharge() == sumCharge) // 
                {
                        int ind;
                        if (proton1->getCharge() == sumCharge)
                        {
                            ind = 0;
                        }

                        else
                        {
                            ind = 1;
                        }
                        StUPCTrack const * protonOfPionCharge = vProtons2SigmaThatCanNOTBePions_TOF[ind];
                        if (vPions3Sigma_NOTOF.size() == 0) {flag = false; return flag;} // 
                        vector <StUPCTrack const *> vPions3Sigma_NOTOF_GOODcharge;
                        
                        for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                        {
                            StUPCTrack const * track = vPions3Sigma_NOTOF[i];
                            if (track->getCharge() != sumCharge )
                            {
                                vPions3Sigma_NOTOF_GOODcharge.push_back(track);
                            }
                        }    
                        if (vPions3Sigma_NOTOF_GOODcharge.size() == 0) {flag = false; return flag;}  //                    

                        vector <double> masses;
                        TVector3 const tryVec(0,0,0);
                        for (int i = 0; i < vPions3Sigma_NOTOF_GOODcharge.size(); i++)
                        {
                            StUPCV0 lambda(vPions3Sigma_NOTOF_GOODcharge[i], protonOfPionCharge, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            masses.push_back( abs(lambda.m() -ExclusiveK0K0::MASS_LAMBDA ));
                        }

                        auto minElement = std::min_element(masses.begin(), masses.end());
                        int minIndex = std::distance(masses.begin(), minElement);

                        vFinalPions.push_back(vPions3Sigma_NOTOF_GOODcharge[minIndex]);
                        vFinalPions.push_back(pion);
                        vFinalProtons.push_back(proton1);
                        vFinalProtons.push_back(proton2);
                }

                else
                {
                    flag = false; return flag;
                }
            }


            else if (vProtons2SigmaThatCanBePions_TOF.size() == 2)
            {
                StUPCTrack const * proton = vProtons2SigmaThatCanNOTBePions_TOF[0];
                StUPCTrack const * pion1 = vProtons2SigmaThatCanBePions_TOF[0];
                StUPCTrack const * pion2 = vProtons2SigmaThatCanBePions_TOF[1];
                 
                if (pion1->getCharge() != pion2->getCharge() )
                {

                        int ind;
                        if (pion1->getCharge() == sumCharge)
                        {
                            ind = 0;
                        }

                        else
                        {
                            ind = 1;
                        }

                        StUPCTrack const * otherPion = vProtons2SigmaThatCanBePions_TOF[ind];
                        if (vProtons2Sigma_NOTOF.size() == 0) {flag = false; return flag;} 
                        vector <StUPCTrack const *> vProtons2Sigma_NOTOF_GOODcharge;
                        
                        for (int i = 0; i < vProtons2Sigma_NOTOF.size(); i++)
                        {
                            StUPCTrack const * track = vProtons2Sigma_NOTOF[i];
                            if (track->getCharge() != sumCharge )
                            {
                                vProtons2Sigma_NOTOF_GOODcharge.push_back(track);
                            }
                        } 
                        if (vProtons2Sigma_NOTOF_GOODcharge.size() == 0) {flag = false; return flag;}                  

                        vector <double> masses;
                        TVector3 const tryVec(0,0,0);
                        for (int i = 0; i < vProtons2Sigma_NOTOF_GOODcharge.size(); i++)
                        {
                            StUPCV0 lambda(otherPion, vProtons2Sigma_NOTOF_GOODcharge[i], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                            masses.push_back( abs(lambda.m() -ExclusiveK0K0::MASS_LAMBDA ));
                        }

                        auto minElement = std::min_element(masses.begin(), masses.end());
                        int minIndex = std::distance(masses.begin(), minElement);

                        vFinalProtons.push_back(vProtons2Sigma_NOTOF_GOODcharge[minIndex]);
                        vFinalProtons.push_back(proton);
                        vFinalPions.push_back(pion1);
                        vFinalPions.push_back(pion2);            
                }

                else // pion 1, pion1, proton -1
                {
                    
          
                    TVector3 const tryVec(0,0,0);
                    StUPCV0 lambda1(pion1, proton, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    StUPCV0 lambda2(pion2, proton, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    

                    int indexOtherPP;
                    if( abs(lambda1.m()-ExclusiveK0K0::MASS_LAMBDA) < abs(lambda2.m()-ExclusiveK0K0::MASS_LAMBDA)  )
                    {
                        vFinalProtons.push_back(proton);
                        vFinalPions.push_back(pion1);
                        indexOtherPP = 1;
                    }
                    else
                    {
                        vFinalPions.push_back(pion2);
                        vFinalProtons.push_back(proton);
                        indexOtherPP = 0;
                    }
                        

                    StUPCTrack const * otherPP = vProtons2SigmaThatCanBePions_TOF[indexOtherPP];
                    vector <StUPCTrack const *> vOtherProtons;  vector <StUPCTrack const *> vOtherPions;

                   
                    for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                    {
                        if (vPions3Sigma_NOTOF[i]->getCharge() != otherPP->getCharge() )
                        {
                            vOtherPions.push_back(vPions3Sigma_NOTOF[i]) ;
                        }
                    }

                    if (vOtherPions.size() == 0) {flag = false; return false;}
                    
                    vector <double> massesPions;
                    for (int i = 0; i < vOtherPions.size(); i++)
                    {
                        StUPCTrack const * track = vOtherPions[i];
                        StUPCV0 lambda1(track, otherPP, ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                        massesPions.push_back(  abs(lambda1.m() - ExclusiveK0K0::MASS_LAMBDA)  );
                    }
                    auto minElementPion = std::min_element(massesPions.begin(), massesPions.end());
                    int minIndexPion = std::distance(massesPions.begin(), minElementPion);
                    vFinalProtons.push_back(otherPP);
                    vFinalPions.push_back(vOtherPions[minIndexPion]);
                    
                }


            }

            else 
            {  
                int charge = vProtons2SigmaThatCanBePions_TOF[0]->getCharge() + vProtons2SigmaThatCanBePions_TOF[1]->getCharge() + vProtons2SigmaThatCanBePions_TOF[2]->getCharge() ;
                
                if (abs(charge) == 3) {
                    flag = false; return flag;
                }
                vector <StUPCTrack const *> vProtonsThatCanBePionsSameCharge; 
                vector <StUPCTrack const *> vProtonsThatCanBePionsUniqeCharge; 

                for (int i = 0; i < 3; i++)
                {
                    if (vProtons2SigmaThatCanBePions_TOF[i]->getCharge() == charge)
                    {
                        vProtonsThatCanBePionsSameCharge.push_back(vProtons2SigmaThatCanBePions_TOF[i]);
                    }

                    else
                    {
                        vProtonsThatCanBePionsUniqeCharge.push_back(vProtons2SigmaThatCanBePions_TOF[i]);
                    }
                }
                
                 TVector3 const tryVec(0,0,0);
                StUPCV0 lVecKaonComb1a(vProtonsThatCanBePionsSameCharge[0], vProtonsThatCanBePionsUniqeCharge[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb1b(vProtonsThatCanBePionsSameCharge[1], vProtonsThatCanBePionsUniqeCharge[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb2a(vProtonsThatCanBePionsSameCharge[0], vProtonsThatCanBePionsUniqeCharge[0], ExclusiveK0K0::MASS_PROTON, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                StUPCV0 lVecKaonComb2b(vProtonsThatCanBePionsSameCharge[1], vProtonsThatCanBePionsUniqeCharge[0], ExclusiveK0K0::MASS_PROTON, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);

                double m1 = abs(lVecKaonComb1a.m() - ExclusiveK0K0::MASS_LAMBDA);
                double m2 = abs(lVecKaonComb1b.m() - ExclusiveK0K0::MASS_LAMBDA);
                double m3 = abs(lVecKaonComb2a.m() - ExclusiveK0K0::MASS_LAMBDA);
                double m4 = abs(lVecKaonComb2b.m() - ExclusiveK0K0::MASS_LAMBDA);

                vector <double> vmas; vmas.push_back(m1); vmas.push_back(m2); vmas.push_back(m3); vmas.push_back(m4);
      
                
                auto minElement = std::min_element(vmas.begin(), vmas.end());
                int minIndex = std::distance(vmas.begin(), minElement);
                int isProt = 0;
                int indexOtherProton;
                if (minIndex == 0)
                {
                    vFinalPions.push_back(vProtonsThatCanBePionsSameCharge[0]);
                    vFinalProtons.push_back(vProtonsThatCanBePionsUniqeCharge[0]);
                    indexOtherProton=1;
                }
                else if (minIndex == 1)
                {
                    vFinalPions.push_back(vProtonsThatCanBePionsSameCharge[1]);
                    vFinalProtons.push_back(vProtonsThatCanBePionsUniqeCharge[0]);
                    indexOtherProton=0;
                }
                else if (minIndex == 2)
                {
                    vFinalProtons.push_back(vProtonsThatCanBePionsSameCharge[0]);
                    vFinalPions.push_back(vProtonsThatCanBePionsUniqeCharge[0]);
                    isProt=1;
                    indexOtherProton=1;
                }

                else
                {
                    vFinalProtons.push_back(vProtonsThatCanBePionsSameCharge[1]);
                    vFinalPions.push_back(vProtonsThatCanBePionsUniqeCharge[0]);
                    isProt=1;
                    indexOtherProton=0;
                }

                vector <double> masses;             
                vector <StUPCTrack const *> vPions3Sigma_NOTOF_GOODcharge;
                 vector <StUPCTrack const *> vProtons3Sigma_NOTOF_GOODcharge;
                for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                {
                    if (vPions3Sigma_NOTOF[i]->getCharge()!= charge)
                    {
                        vPions3Sigma_NOTOF_GOODcharge.push_back(vPions3Sigma_NOTOF[i]);
                    }
                }

                if (vPions3Sigma_NOTOF_GOODcharge.size()== 0) {flag = false; return flag;}

                if (isProt == 0)
                {

                    for (int i = 0; i < vPions3Sigma_NOTOF_GOODcharge.size(); i++)
                    {
                        StUPCV0 lambda(vPions3Sigma_NOTOF_GOODcharge[i], vProtonsThatCanBePionsSameCharge[indexOtherProton], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PROTON, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                        masses.push_back( abs(lambda.m() -ExclusiveK0K0::MASS_LAMBDA ));
                    }

                    auto minElement2 = std::min_element(masses.begin(), masses.end());
                    int minIndex2 = std::distance(masses.begin(), minElement2);
                    vFinalProtons.push_back(vProtonsThatCanBePionsSameCharge[indexOtherProton]);
                    vFinalPions.push_back(vPions3Sigma_NOTOF_GOODcharge[minIndex2]);
                }

                else
                {
                    for (int i = 0; i < vProtons2Sigma_NOTOF.size(); i++)
                    {
                        if (vProtons2Sigma_NOTOF[i]->getCharge()!= charge)
                        {
                            vProtons3Sigma_NOTOF_GOODcharge.push_back(vProtons2Sigma_NOTOF[i]);
                        }
                    }

                    if (vProtons3Sigma_NOTOF_GOODcharge.empty()) return false; 

                    for (int i = 0; i < vProtons3Sigma_NOTOF_GOODcharge.size(); i++)
                    {
                        StUPCV0 lambda(vProtons3Sigma_NOTOF_GOODcharge[i], vProtonsThatCanBePionsSameCharge[indexOtherProton], ExclusiveK0K0::MASS_PROTON, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                        masses.push_back( abs(lambda.m() -ExclusiveK0K0::MASS_LAMBDA ));
                    }

                    auto minElement2 = std::min_element(masses.begin(), masses.end());
                    int minIndex2 = std::distance(masses.begin(), minElement2);
                    vFinalPions.push_back(vProtonsThatCanBePionsSameCharge[indexOtherProton]);
                    vFinalProtons.push_back(vProtons3Sigma_NOTOF_GOODcharge[minIndex2]);

                }
                cout << vFinalPions[0]->getCharge() << vFinalPions[1]->getCharge() << vFinalProtons[0]->getCharge() << vFinalProtons[1]->getCharge() << endl;

                flag = true;                
            }         
        }   
        else
        {
            flag = false;
        }

    }
    else
    {
        flag = false;return flag;
    }

    return flag;
}

/*
bool  FindPions(  StUPCEvent *upcEvt, vector <StUPCTrack const*> &tracksWithTofHit, vector <StUPCTrack const*> &tracksWithoutTofHit, vector <StUPCTrack const*> &goodTracksWithoutTofHit,vector <StUPCTrack const*> &  vPosNegPionLeadingKaon, vector <StUPCTrack const*> & vPosNegPionSubLeadingKaon, double * beamPar)
{
    bool flag = true;
    vector <StUPCTrack const *> posPion;
    vector <StUPCTrack const *> negPion;

    if (tracksWithTofHit.size() == 5)
    {
        for (unsigned long int i = 0; i < tracksWithTofHit.size(); i++)
        {
            if( tracksWithTofHit[i]->getCharge() == 1)
            {
                posPion.push_back(tracksWithTofHit[i]);
            }
            else if (tracksWithTofHit[i]->getCharge() == -1)
            {
                negPion.push_back(tracksWithTofHit[i]);
            }
        }  

        vector  <StUPCTrack const *> vec3;
        vector  <StUPCTrack const *> vec2; 

        if (negPion.size() == 3) { vec3 = negPion; vec2 = posPion;}    
        else {vec2 = negPion; vec3 = posPion;}    

        vector <vector <int>> indices;
        vector <double> masses;
        vector <vector<StUPCTrack const *>> tracks5;
        TVector3 const tryVec(0,0,0);

        for (int i = 0; i < vec3.size(); i++)
        {
            for (int j = 0; j < vec3.size(); j++)
            {
                if (i!=j)
                {
                    vector <StUPCTrack const *> t;
                    
                    // Allocate on the stack instead of the heap to prevent leaks and speed up the loop
                    StUPCV0 lVecKaonComb1(vec3[i], vec2[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true);
                    StUPCV0 lVecKaonComb2(vec3[j], vec2[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
                    
                    // Update pointer accesses (->) to stack accesses (.)
                    double dcaDau1 = lVecKaonComb1.dcaDaughters();
                    double dcaDau2 = lVecKaonComb2.dcaDaughters();
                    double dcaBeam1 = lVecKaonComb1.DCABeamLine();
                    double dcaBeam2 = lVecKaonComb2.DCABeamLine();

                    double cos1 = lVecKaonComb1.pointingAngleHypo();
                    double cos2 = lVecKaonComb2.pointingAngleHypo();
                    double len1 = lVecKaonComb1.decayLengthHypo();
                    double len2 = lVecKaonComb2.decayLengthHypo();

                    if (dcaDau1 < 2.5 and dcaDau2 < 2.5 and dcaBeam1 < 2.5 and dcaBeam2 < 2.5  and (cos1>0.925 or len1 < 3.0) and  (cos2>0.925 or len2 < 3.0) )
                    {
                        double distMass = sqrt(pow((lVecKaonComb1.m()-ExclusiveK0K0::MASS_KAON), 2) + pow((lVecKaonComb2.m()-ExclusiveK0K0::MASS_KAON), 2));
                        masses.push_back(distMass);
                        t.push_back(vec3[i]);
                        t.push_back(vec3[j]);
                        tracks5.push_back(t);
                    }
                }
            }
        }

        if (masses.size() == 0)
        {
            flag = false;
            return flag;
        }
           
        auto minElement = std::min_element(masses.begin(), masses.end());
        int minIndex = std::distance(masses.begin(), minElement);

        vector <StUPCTrack const *> d = tracks5[minIndex];
        StUPCV0 kaon1(d[0], vec2[0],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true);                
        StUPCV0 kaon2(d[1], vec2[1],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true);   
        
        if (kaon1.pt() > kaon2.pt())
        {
            vPosNegPionLeadingKaon.push_back(d[0]); vPosNegPionLeadingKaon.push_back(vec2[0]);
            vPosNegPionSubLeadingKaon.push_back(d[1]); vPosNegPionSubLeadingKaon.push_back(vec2[1]);
        }

        else
        {
            vPosNegPionSubLeadingKaon.push_back(d[0]); vPosNegPionSubLeadingKaon.push_back(vec2[0]);
            vPosNegPionLeadingKaon.push_back(d[1]); vPosNegPionLeadingKaon.push_back(vec2[1]);
        }
    }

    else if (tracksWithTofHit.size() == 4)
    {
        double distSumSquaredComb1, distSumSquaredComb2;
        for (unsigned long int i = 0; i < tracksWithTofHit.size(); i++)
        {
            if( tracksWithTofHit[i]->getCharge() == 1)
            {
                posPion.push_back(tracksWithTofHit[i]);
            }
            else if (tracksWithTofHit[i]->getCharge() == -1)
            {
                negPion.push_back(tracksWithTofHit[i]);
            }
        }

        TVector3 const tryVec(0,0,0);
        StUPCV0 lVecKaonComb1a(posPion[0], negPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),true);
        StUPCV0 lVecKaonComb1b(posPion[1], negPion[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
        StUPCV0 lVecKaonComb2a(posPion[0], negPion[1], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
        StUPCV0 lVecKaonComb2b(posPion[1], negPion[0], ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar,upcEvt->getMagneticField(), true);
    
        distSumSquaredComb1 = sqrt(pow((lVecKaonComb1a.m()-ExclusiveK0K0::MASS_KAON), 2) + pow((lVecKaonComb1b.m()-ExclusiveK0K0::MASS_KAON), 2));
        distSumSquaredComb2 = sqrt(pow((lVecKaonComb2a.m()-ExclusiveK0K0::MASS_KAON), 2) + pow((lVecKaonComb2b.m()-ExclusiveK0K0::MASS_KAON), 2));

        if (distSumSquaredComb1 < distSumSquaredComb2)
        {
            if (lVecKaonComb1a.pt() > lVecKaonComb1b.pt())
            {
                vPosNegPionLeadingKaon.push_back(posPion[0]);
                vPosNegPionLeadingKaon.push_back(negPion[0]);
                vPosNegPionSubLeadingKaon.push_back(posPion[1]);
                vPosNegPionSubLeadingKaon.push_back(negPion[1]);
            }
            else
            {
                vPosNegPionLeadingKaon.push_back(posPion[1]);
                vPosNegPionLeadingKaon.push_back(negPion[1]);
                vPosNegPionSubLeadingKaon.push_back(posPion[0]);
                vPosNegPionSubLeadingKaon.push_back(negPion[0]);
            }
        }

        else
        {
            if (lVecKaonComb2a.pt() > lVecKaonComb2b.pt())
            {
                vPosNegPionLeadingKaon.push_back(posPion[0]);
                vPosNegPionLeadingKaon.push_back(negPion[1]);
                vPosNegPionSubLeadingKaon.push_back(posPion[1]);
                vPosNegPionSubLeadingKaon.push_back(negPion[0]);
            }
            else
            {
                vPosNegPionLeadingKaon.push_back(posPion[1]);
                vPosNegPionLeadingKaon.push_back(negPion[0]);
                vPosNegPionSubLeadingKaon.push_back(posPion[0]);
                vPosNegPionSubLeadingKaon.push_back(negPion[1]);
            }
        }
    }

    else if (tracksWithTofHit.size() == 3)
    {
        int complementaryCharge = goodTracksWithoutTofHit[0]->getCharge();
        int sumTofCharge = tracksWithTofHit[0]->getCharge() + tracksWithTofHit[1]->getCharge() + tracksWithTofHit[2]->getCharge();

        vector <StUPCTrack const *> twoFoundTracks;
        vector <StUPCTrack const *> oneFoundTrack;

        for (int i = 0; i < tracksWithTofHit.size(); i++)
        {
            if (tracksWithTofHit[i]->getCharge() == complementaryCharge)
            {
                oneFoundTrack.push_back(tracksWithTofHit[i]);
            }
            
            else
            {
                twoFoundTracks.push_back(tracksWithTofHit[i]);
            }
        }

        vector <double> dist1;
        vector <double> dist2;
        TVector3 const tryVec(0,0,0);

        for (int i = 0; i < goodTracksWithoutTofHit.size(); i++)
        {
            StUPCTrack const* tempTrack =  goodTracksWithoutTofHit[i];
            StUPCV0 lVecKaonComb1a(twoFoundTracks[0], oneFoundTrack[0],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true);
            StUPCV0 lVecKaonComb1b(twoFoundTracks[1], tempTrack,ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
           
            StUPCV0 lVecKaonComb2a(twoFoundTracks[1], oneFoundTrack[0],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true);
            StUPCV0 lVecKaonComb2b(twoFoundTracks[0], tempTrack,ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
                  
            double massDist1 = sqrt(pow((lVecKaonComb1a.m()-ExclusiveK0K0::MASS_KAON),2) + pow((lVecKaonComb1b.m()-ExclusiveK0K0::MASS_KAON),2));   
            double massDist2 = sqrt(pow((lVecKaonComb2a.m()-ExclusiveK0K0::MASS_KAON),2) + pow((lVecKaonComb2b.m()-ExclusiveK0K0::MASS_KAON),2));   
            dist1.push_back(massDist1);
            dist2.push_back(massDist2);   
        } 

        auto minElement1 = std::min_element(dist1.begin(), dist1.end());
        int minIndex1 = std::distance(dist1.begin(), minElement1);

        auto minElement2 = std::min_element(dist2.begin(), dist2.end());
        int minIndex2 = std::distance(dist2.begin(), minElement2);

        if (dist1[minIndex1] < dist2[minIndex2])
        {
            vPosNegPionLeadingKaon.push_back(twoFoundTracks[0]); vPosNegPionLeadingKaon.push_back(oneFoundTrack[0]);
            vPosNegPionSubLeadingKaon.push_back(twoFoundTracks[1]); vPosNegPionSubLeadingKaon.push_back(goodTracksWithoutTofHit[minIndex1]);
        }

        else
        {
            vPosNegPionLeadingKaon.push_back(twoFoundTracks[1]); vPosNegPionLeadingKaon.push_back(oneFoundTrack[0]);
            vPosNegPionSubLeadingKaon.push_back(twoFoundTracks[0]); vPosNegPionSubLeadingKaon.push_back(goodTracksWithoutTofHit[minIndex2]);
        }
    }

    else if (tracksWithTofHit.size() == 2)
    {
        int sumCharge = tracksWithTofHit[0]->getCharge() + tracksWithTofHit[1]->getCharge();
        if (sumCharge == 0)
        {    
            vector <StUPCTrack const *> firstGoodTracksWithoutTofHit; vector <StUPCTrack const *> secondGoodTracksWithoutTofHit;
            for (int i = 0; i < goodTracksWithoutTofHit.size(); i++)
            {
                if (goodTracksWithoutTofHit[i]->getCharge() == -1*tracksWithTofHit[0]->getCharge())
                {
                    firstGoodTracksWithoutTofHit.push_back(goodTracksWithoutTofHit[i]);
                }
                else
                {
                    secondGoodTracksWithoutTofHit.push_back(goodTracksWithoutTofHit[i]);
                }
            }


            vector <double> dist1; vector <double> dist2; TVector3 const tryVec(0,0,0);
            vector <double> pt1; vector <double> pt2;
            for (int i = 0; i < firstGoodTracksWithoutTofHit.size(); i++) 
            {
                StUPCV0 lVecKaonComb1(tracksWithTofHit[0], firstGoodTracksWithoutTofHit[i],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
                double massDist = pow((lVecKaonComb1.m()-ExclusiveK0K0::MASS_KAON),2);
                dist1.push_back(massDist);
                pt1.push_back(lVecKaonComb1.pt());
            }

            for (int i = 0; i < secondGoodTracksWithoutTofHit.size(); i++)
            {
                StUPCV0 lVecKaonComb2(tracksWithTofHit[1], secondGoodTracksWithoutTofHit[i],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
                double massDist = pow((lVecKaonComb2.m()-ExclusiveK0K0::MASS_KAON),2);
                dist2.push_back(massDist);
                pt2.push_back(lVecKaonComb2.pt());
            }

            auto minElement1 = std::min_element(dist1.begin(), dist1.end());
            int minIndex1 = std::distance(dist1.begin(), minElement1);

            auto minElement2 = std::min_element(dist2.begin(), dist2.end());
            int minIndex2 = std::distance(dist2.begin(), minElement2);     

            double pt1Max = pt1[minIndex1]; double pt2Max = pt2[minIndex2];
            
            if (pt1Max >= pt2Max)
            {
                vPosNegPionLeadingKaon.push_back(tracksWithTofHit[0]);  vPosNegPionLeadingKaon.push_back(firstGoodTracksWithoutTofHit[minIndex1]);
                vPosNegPionSubLeadingKaon.push_back(tracksWithTofHit[1]); vPosNegPionSubLeadingKaon.push_back(secondGoodTracksWithoutTofHit[minIndex2]);
            }

            else
            {
                vPosNegPionSubLeadingKaon.push_back(tracksWithTofHit[0]);  vPosNegPionSubLeadingKaon.push_back(firstGoodTracksWithoutTofHit[minIndex1]);
                vPosNegPionLeadingKaon.push_back(tracksWithTofHit[1]); vPosNegPionLeadingKaon.push_back(secondGoodTracksWithoutTofHit[minIndex2]);
            }
       }

        if (sumCharge == 2 or sumCharge == -2)
        {
            vector <double> dist;
            vector <vector <int>> ind; 
            vector <vector <double>> pt; 
            TVector3 const tryVec(0,0,0);
            for (int i = 0 ; i < goodTracksWithoutTofHit.size(); i++)
            {
                for (int j = 0; j < goodTracksWithoutTofHit.size(); j++)
                {
                    if (i!=j)
                    {
                        StUPCV0 lVecKaonComb1(tracksWithTofHit[0], goodTracksWithoutTofHit[i],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
                        StUPCV0 lVecKaonComb2(tracksWithTofHit[1], goodTracksWithoutTofHit[j],ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION, 1, 1, tryVec, beamPar, upcEvt->getMagneticField(),  true); 
                        double massDist = sqrt(pow((lVecKaonComb1.m()-ExclusiveK0K0::MASS_KAON),2) + pow((lVecKaonComb2.m()-ExclusiveK0K0::MASS_KAON),2));   
                        dist.push_back(massDist);
                        vector <int> in; in.push_back(i); in.push_back(j);
                        vector <double> p; p.push_back(lVecKaonComb1.pt()); p.push_back(lVecKaonComb2.pt());
                        ind.push_back(in);
                        pt.push_back(p);
                    }
                }
            }
            auto minElement = std::min_element(dist.begin(), dist.end());
            int minIndex = std::distance(dist.begin(), minElement);
            int iMin = ind[minIndex][0]; int jMin = ind[minIndex][1];
            double pt1Max = pt[minIndex][0]; double pt2Max = pt[minIndex][1];

            if (pt1Max >= pt2Max)
            {
                vPosNegPionLeadingKaon.push_back(tracksWithTofHit[0]);  vPosNegPionLeadingKaon.push_back(goodTracksWithoutTofHit[iMin]);
                vPosNegPionSubLeadingKaon.push_back(tracksWithTofHit[1]); vPosNegPionSubLeadingKaon.push_back(goodTracksWithoutTofHit[jMin]);         
            }

            else
            {
                vPosNegPionSubLeadingKaon.push_back(tracksWithTofHit[0]);  vPosNegPionSubLeadingKaon.push_back(goodTracksWithoutTofHit[iMin]);
                vPosNegPionLeadingKaon.push_back(tracksWithTofHit[1]); vPosNegPionLeadingKaon.push_back(goodTracksWithoutTofHit[jMin]);
            }
        }
    }
    // ENFORCE [POSITIVE, NEGATIVE] DAUGHTER ORDERING
    if (flag && vPosNegPionLeadingKaon.size() == 2 && vPosNegPionSubLeadingKaon.size() == 2) {
        // Swap leading kaon daughters if the first one is negative
        if (vPosNegPionLeadingKaon[0]->getCharge() < 0) {
            std::swap(vPosNegPionLeadingKaon[0], vPosNegPionLeadingKaon[1]);
        }
        // Swap subleading kaon daughters if the first one is negative
        if (vPosNegPionSubLeadingKaon[0]->getCharge() < 0) {
            std::swap(vPosNegPionSubLeadingKaon[0], vPosNegPionSubLeadingKaon[1]);
        }
    }

    return flag;
}
*/


bool FindPions(
    StUPCEvent* upcEvt,
    std::vector<StUPCTrack const*>& tracksWithTofHit,
    std::vector<StUPCTrack const*>& tracksWithoutTofHit,
    std::vector<StUPCTrack const*>& goodTracksWithoutTofHit,
    std::vector<StUPCTrack const*>& vPosNegPionLeadingKaon,
    std::vector<StUPCTrack const*>& vPosNegPionSubLeadingKaon,
    double* beamPar,
    const CutConfig& config)
{
    
    vPosNegPionLeadingKaon.clear();
    vPosNegPionSubLeadingKaon.clear();

   
    (void)tracksWithoutTofHit;

    const std::size_t nTof = tracksWithTofHit.size();
    if (!upcEvt || !beamPar || nTof < 2 || nTof > 5)
        return false;

    // The number of TOF tracks is part of the event category. Reject a
    // malformed TOF list rather than silently changing that category by
    // removing nulls, duplicate pointers, or non-pion charge values.
    for (std::size_t i = 0; i < nTof; ++i)
    {
        StUPCTrack const* track = tracksWithTofHit[i];
        if (!track || (track->getCharge() != 1 && track->getCharge() != -1))
            return false;
        if (std::find(tracksWithTofHit.begin(), tracksWithTofHit.begin() + i,
                      track) != tracksWithTofHit.begin() + i)
            return false;
    }

    // For 2/3 TOF, make a clean, unique list of complementary tracks.
    // Vector membership defines TOF status here, as in SeparateTracks.
    // A track already in the TOF list cannot also be its own complement.
    // For 4/5 TOF no non-TOF tracks are needed or considered.
    std::vector<StUPCTrack const*> complementaryTracks;
    if (nTof <= 3)
    {
        for (StUPCTrack const* track : goodTracksWithoutTofHit)
        {
            if (!track || (track->getCharge() != 1 && track->getCharge() != -1))
                continue;
            if (std::find(tracksWithTofHit.begin(), tracksWithTofHit.end(),
                          track) != tracksWithTofHit.end())
                continue;
            if (std::find(complementaryTracks.begin(), complementaryTracks.end(),
                          track) == complementaryTracks.end())
                complementaryTracks.push_back(track);
        }
    }

    // Cache only the information needed to combine surviving kaons.
    // Construct each StUPCV0 once; it stays on the stack. Keeping scalar
    // results also avoids copying StUPCV0, whose copy constructor is private.
    struct KaonCandidate
    {
        StUPCTrack const* positive;
        StUPCTrack const* negative;
        double massDistanceSquared;
        double pt;
    };
    std::vector<KaonCandidate> twoTofCandidates; // TOF + TOF daughters
    std::vector<KaonCandidate> oneTofCandidates; // TOF + non-TOF daughters
    const TVector3 origin(0, 0, 0);

    // Build and topology-test ONE possible kaon.
    // nTofDaughters is the TOF content of this kaon, not the whole event.
    const auto addCandidate = [&](StUPCTrack const* first,
                                  StUPCTrack const* second,
                                  int nTofDaughters)
    {
        if (first == second || first->getCharge() + second->getCharge() != 0)
            return;

        // Always construct in [pi+, pi-] order
        StUPCTrack const* positive = first->getCharge() > 0 ? first : second;
        StUPCTrack const* negative = first->getCharge() < 0 ? first : second;
        StUPCV0 kaon(positive, negative,
                     ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION,
                     1, 1, origin, beamPar, upcEvt->getMagneticField(), true);

        const double dcaDaughters = kaon.dcaDaughters();
        const double dcaBeam = kaon.DCABeamLine();
        const double cosPA = kaon.pointingAngleHypo();
        const bool bothDaughtersHaveTof = nTofDaughters == 2;

        // The names ending in "4" refer to the fully TOF-matched kaon
        // cuts. They also apply to the two-TOF-daughter kaon in 3-TOF
        // events and to both kaons in 5-TOF events.
        const double dcaDaughtersCut = bothDaughtersHaveTof
            ? config.dcaDaughters4 : config.dcaDaughters23;
        const double dcaBeamCut = bothDaughtersHaveTof
            ? config.dcaBeamline4 : config.dcaBeamline23;

        // Reject non-finite reconstruction results 
        if (!std::isfinite(dcaDaughters) || !std::isfinite(dcaBeam) ||
            !std::isfinite(cosPA) ||
            !(dcaDaughters <= dcaDaughtersCut) || !(dcaBeam <= dcaBeamCut))
            return;

        if (bothDaughtersHaveTof)
        {
            // Two TOF daughters: a short decay OR good pointing is enough.
            // Nominal values: decay length <= 3 cm OR cosine >= 0.925.
            const double decayLength = kaon.decayLengthHypo();
            if (!std::isfinite(decayLength) ||
                !(decayLength <= config.decayLength || cosPA >= config.cosPA))
                return;
        }
        else
        {
            // One TOF daughter: require the tighter pointing cosine.
            // There is NO short-decay exception for this category.
            // Nominal value: cosine >= 0.95.
            if (!(cosPA >= config.cosPA23))
                return;
        }

        // Only topology-passing pairs enter mass ranking. 
        const double mass = kaon.m();
        const double pt = kaon.pt();
        if (!std::isfinite(mass) || !std::isfinite(pt))
            return;
        const double deltaMass = mass - ExclusiveK0K0::MASS_KAON;
        const double massDistanceSquared = deltaMass * deltaMass;
        if (!std::isfinite(massDistanceSquared))
            return;

        const KaonCandidate candidate = {positive, negative, massDistanceSquared, pt};
        if (bothDaughtersHaveTof)
            twoTofCandidates.push_back(candidate);
        else
            oneTofCandidates.push_back(candidate);
    };

    // Allowed daughter compositions, 
    //
    //   Event TOF count    Kaon 1 daughters    Kaon 2 daughters
    //          5              TOF + TOF         TOF + TOF
    //          4              TOF + TOF         TOF + TOF
    //          3              TOF + TOF         TOF + non-TOF
    //          2              TOF + non-TOF     TOF + non-TOF
    //
    // Thus 5-TOF selects four of the five tracks; 2/3/4-TOF uses every
    // supplied TOF track. A (TOF+TOF, non-TOF+non-TOF) combination is NOT
    // introduced in the 2-TOF sample.
    if (nTof >= 3)
    {
        for (std::size_t i = 0; i < nTof; ++i)
            for (std::size_t j = i + 1; j < nTof; ++j)
                addCandidate(tracksWithTofHit[i], tracksWithTofHit[j], 2);
    }
    if (nTof <= 3)
    {
        for (StUPCTrack const* tofTrack : tracksWithTofHit)
            for (StUPCTrack const* nonTofTrack : complementaryTracks)
                addCandidate(tofTrack, nonTofTrack, 1);
    }

    bool found = false;
    double bestScore = std::numeric_limits<double>::infinity();
    KaonCandidate bestFirst = {nullptr, nullptr, 0.0, 0.0};
    KaonCandidate bestSecond = {nullptr, nullptr, 0.0, 0.0};

    // Both candidates have ALREADY passed topology. Now require disjoint
    // daughters, then compare their combined squared mass distance.
    // With [positive, negative] ordering, checking the two positive pointers
    // and the two negative pointers suffices to exclude any shared track.
    const auto considerCombination = [&](const KaonCandidate& first,
                                         const KaonCandidate& second)
    {
        if (first.positive == second.positive || first.negative == second.negative)
            return;
        const double score = first.massDistanceSquared + second.massDistanceSquared;
        if (!std::isfinite(score))
            return;

       
        if (!found || score < bestScore)
        {
            found = true;
            bestScore = score;
            bestFirst = first;
            bestSecond = second;
        }
    };

    if (nTof >= 4)
    {
        // 4/5 TOF: try every unordered pair of fully matched kaons.
        // Disjoint daughters enforce the required two pi+ and two pi-.
        for (std::size_t i = 0; i < twoTofCandidates.size(); ++i)
            for (std::size_t j = i + 1; j < twoTofCandidates.size(); ++j)
                considerCombination(twoTofCandidates[i], twoTofCandidates[j]);
    }
    else if (nTof == 3)
    {
        // 3 TOF: one fully matched kaon and one partially matched kaon.
        // Disjointness ensures all three TOF tracks are used exactly once.
        // This includes BOTH possible pairings and every allowed complement.
        for (const KaonCandidate& fullyMatched : twoTofCandidates)
            for (const KaonCandidate& partiallyMatched : oneTofCandidates)
                considerCombination(fullyMatched, partiallyMatched);
    }
    else
    {
        // 2 TOF: each kaon must contain one TOF track. This single search
        // handles both same-sign and opposite-sign TOF inputs. Disjointness
        // prevents reusing either a TOF track or a non-TOF complement.
        for (std::size_t i = 0; i < oneTofCandidates.size(); ++i)
            for (std::size_t j = i + 1; j < oneTofCandidates.size(); ++j)
                considerCombination(oneTofCandidates[i], oneTofCandidates[j]);
    }

    
    if (!found)
        return false;

   
    if (nTof != 3 && bestSecond.pt > bestFirst.pt)
        std::swap(bestFirst, bestSecond);

    vPosNegPionLeadingKaon = {bestFirst.positive, bestFirst.negative};
    vPosNegPionSubLeadingKaon = {bestSecond.positive, bestSecond.negative};
    return true;
}

bool FindLambdas(
    StUPCEvent* upcEvt,
    std::vector<StUPCTrack const*>& tracksWithTofHit,
    std::vector<StUPCTrack const*>& tracksWithoutTofHit,
    std::vector<StUPCTrack const*>& goodTracksWithoutTofHit,
    std::vector<StUPCTrack const*>& vProtonPionLeadingLambda,
    std::vector<StUPCTrack const*>& vProtonPionSubLeadingLambda,
    double* beamPar,
    const CutConfig& config)
{

    vProtonPionLeadingLambda.clear();
    vProtonPionSubLeadingLambda.clear();

   
    (void)tracksWithoutTofHit;

    const std::size_t nTof = tracksWithTofHit.size();
    if (!upcEvt || !beamPar || nTof < 2 || nTof > 5)
        return false;

    // The number of TOF tracks is part of the event category. Reject a
    // malformed TOF list rather than silently changing that category by
    // removing nulls, duplicate pointers, or non-unit charge values.
    for (std::size_t i = 0; i < nTof; ++i)
    {
        StUPCTrack const* track = tracksWithTofHit[i];
        if (!track || (track->getCharge() != 1 && track->getCharge() != -1))
            return false;
        if (std::find(tracksWithTofHit.begin(), tracksWithTofHit.begin() + i,
                      track) != tracksWithTofHit.begin() + i)
            return false;
    }

    // For 2/3 TOF, make a clean, unique list of complementary tracks.
    // Vector membership defines TOF status here, as in SeparateTracks.
    // A track already in the TOF list cannot also be its own complement.
    // For 4/5 TOF no non-TOF tracks are needed or considered.
    std::vector<StUPCTrack const*> complementaryTracks;
    if (nTof <= 3)
    {
        for (StUPCTrack const* track : goodTracksWithoutTofHit)
        {
            if (!track || (track->getCharge() != 1 && track->getCharge() != -1))
                continue;
            if (std::find(tracksWithTofHit.begin(), tracksWithTofHit.end(),
                          track) != tracksWithTofHit.end())
                continue;
            if (std::find(complementaryTracks.begin(), complementaryTracks.end(),
                          track) == complementaryTracks.end())
                complementaryTracks.push_back(track);
        }
    }

    // Cache only the information needed to combine surviving lambdas.
    // Construct each StUPCV0 once; it stays on the stack. Keeping scalar
    // results also avoids copying StUPCV0, whose copy constructor is private.
    struct LambdaCandidate
    {
        StUPCTrack const* positive;
        StUPCTrack const* negative;
        bool protonIsPositive; // true: Lambda (p, pi-), false: anti-Lambda (p-bar, pi+)
        double massDistanceSquared;
        double pt;
    };
    std::vector<LambdaCandidate> twoTofCandidates; // TOF + TOF daughters
    std::vector<LambdaCandidate> oneTofCandidates; // TOF + non-TOF daughters
    const TVector3 origin(0, 0, 0);

    // Build and topology-test the possible lambdas of ONE track pair.
    // nTofDaughters is the TOF content of this lambda, not the whole event.
    const auto addCandidate = [&](StUPCTrack const* first,
                                  StUPCTrack const* second,
                                  int nTofDaughters)
    {
        if (first == second || first->getCharge() + second->getCharge() != 0)
            return;

        StUPCTrack const* positive = first->getCharge() > 0 ? first : second;
        StUPCTrack const* negative = first->getCharge() < 0 ? first : second;

        // the same pair is tested in BOTH mass hypotheses - lambda or antilambda
        // Always construct as [proton, pion]
        for (const bool protonIsPositive : {true, false}) //check both hypotheses
        {
            StUPCTrack const* proton = protonIsPositive ? positive : negative;
            StUPCTrack const* pion   = protonIsPositive ? negative : positive;
            StUPCV0 lambda(proton, pion,
                           ExclusiveK0K0::MASS_PROTON, ExclusiveK0K0::MASS_PION,
                           1, 1, origin, beamPar, upcEvt->getMagneticField(), true);

            const double dcaDaughters = lambda.dcaDaughters();
            const double dcaBeam = lambda.DCABeamLine();
            const double cosPA = lambda.pointingAngleHypo();
            const bool bothDaughtersHaveTof = nTofDaughters == 2;

            // The names ending in "4" refer to the fully TOF-matched lambda
            // cuts. They also apply to the two-TOF-daughter lambda in 3-TOF
            // events and to both lambdas in 5-TOF events.
            const double dcaDaughtersCut = bothDaughtersHaveTof
                ? config.dcaDaughters4 : config.dcaDaughters23;
            const double dcaBeamCut = bothDaughtersHaveTof
                ? config.dcaBeamline4 : config.dcaBeamline23;

            // Reject non-finite reconstruction results 
            if (!std::isfinite(dcaDaughters) || !std::isfinite(dcaBeam) ||
                !std::isfinite(cosPA) ||
                !(dcaDaughters < dcaDaughtersCut) || !(dcaBeam < dcaBeamCut))
                continue;

            // decay length is an additional upper limit; a very large
            // config.decayLength switches it off. Nominal: cosine >= 0.925.
            const double decayLength = lambda.decayLengthHypo();
            if (!std::isfinite(decayLength) || !(decayLength <= config.decayLength))
                continue;
            if (bothDaughtersHaveTof)
            {
                if (!(cosPA >= config.cosPA))
                    continue;
            }
            else
            {
                if (!(cosPA >= config.cosPA23))
                    continue;
            }

            // Only topology-passing pairs enter mass ranking. 
            const double mass = lambda.m();
            const double pt = lambda.pt();
            if (!std::isfinite(mass) || !std::isfinite(pt))
                continue;
            const double deltaMass = mass - ExclusiveK0K0::MASS_LAMBDA;
            const double massDistanceSquared = deltaMass * deltaMass;
            if (!std::isfinite(massDistanceSquared))
                continue;

            const LambdaCandidate candidate = {positive, negative, protonIsPositive, massDistanceSquared, pt};
            if (bothDaughtersHaveTof)
                twoTofCandidates.push_back(candidate);
            else
                oneTofCandidates.push_back(candidate);
        }
    };

    // Allowed daughter compositions, 
    //
    //   Event TOF count    Lambda 1 daughters    Lambda 2 daughters
    //          5              TOF + TOF           TOF + TOF
    //          4              TOF + TOF           TOF + TOF
    //          3              TOF + TOF           TOF + non-TOF
    //          2              TOF + non-TOF       TOF + non-TOF
    //
    // Thus 5-TOF selects four of the five tracks; 2/3/4-TOF uses every
    // supplied TOF track. A (TOF+TOF, non-TOF+non-TOF) combination is NOT
    // introduced in the 2-TOF sample.
    if (nTof >= 3)
    {
        for (std::size_t i = 0; i < nTof; ++i)
            for (std::size_t j = i + 1; j < nTof; ++j)
                addCandidate(tracksWithTofHit[i], tracksWithTofHit[j], 2);
    }
    if (nTof <= 3)
    {
        for (StUPCTrack const* tofTrack : tracksWithTofHit)
            for (StUPCTrack const* nonTofTrack : complementaryTracks)
                addCandidate(tofTrack, nonTofTrack, 1);
    }

    bool found = false;
    double bestScore = std::numeric_limits<double>::infinity();
    LambdaCandidate bestFirst = {nullptr, nullptr, false, 0.0, 0.0};
    LambdaCandidate bestSecond = {nullptr, nullptr, false, 0.0, 0.0};

    // Both candidates have ALREADY passed topology. Now require disjoint
    // daughters then compare their combined squared mass distance.
    // With [positive, negative] storage, checking the two positive pointers
    // and the two negative pointers suffices to exclude any shared track.
    const auto considerCombination = [&](const LambdaCandidate& first,
                                         const LambdaCandidate& second)
    {
        if (first.positive == second.positive || first.negative == second.negative)
            return;
        if (first.protonIsPositive == second.protonIsPositive)
            return;
        const double score = first.massDistanceSquared + second.massDistanceSquared;
        if (!std::isfinite(score))
            return;

       
        if (!found || score < bestScore)
        {
            found = true;
            bestScore = score;
            bestFirst = first;
            bestSecond = second;
        }
    };

    if (nTof >= 4)
    {
        // 4/5 TOF: try every unordered pair of fully matched lambdas.
        // Disjoint daughters enforce two positive and two negative tracks.
        for (std::size_t i = 0; i < twoTofCandidates.size(); ++i)
            for (std::size_t j = i + 1; j < twoTofCandidates.size(); ++j)
                considerCombination(twoTofCandidates[i], twoTofCandidates[j]);
    }
    else if (nTof == 3)
    {
        // 3 TOF: one fully matched lambda and one partially matched lambda.
        // Disjointness ensures all three TOF tracks are used exactly once.
        // This includes BOTH possible pairings and every allowed complement.
        for (const LambdaCandidate& fullyMatched : twoTofCandidates)
            for (const LambdaCandidate& partiallyMatched : oneTofCandidates)
                considerCombination(fullyMatched, partiallyMatched);
    }
    else
    {
        // 2 TOF: each lambda must contain one TOF track. This single search
        // handles both same-sign and opposite-sign TOF inputs. Disjointness
        // prevents reusing either a TOF track or a non-TOF complement.
        for (std::size_t i = 0; i < oneTofCandidates.size(); ++i)
            for (std::size_t j = i + 1; j < oneTofCandidates.size(); ++j)
                considerCombination(oneTofCandidates[i], oneTofCandidates[j]);
    }

    
    if (!found)
        return false;

   
    if (nTof != 3 && bestSecond.pt > bestFirst.pt)
        std::swap(bestFirst, bestSecond);

    // Return in [proton, pion] order
    vProtonPionLeadingLambda = bestFirst.protonIsPositive
        ? std::vector<StUPCTrack const*>{bestFirst.positive, bestFirst.negative}
        : std::vector<StUPCTrack const*>{bestFirst.negative, bestFirst.positive};
    vProtonPionSubLeadingLambda = bestSecond.protonIsPositive
        ? std::vector<StUPCTrack const*>{bestSecond.positive, bestSecond.negative}
        : std::vector<StUPCTrack const*>{bestSecond.negative, bestSecond.positive};
    return true;
}

bool CheckPtMiss(StUPCV0 &leadingKaon, StUPCV0 &subLeadingKaon, TLorentzVector protonE, TLorentzVector protonW, double & pTmiss)
{
    double pXmiss = leadingKaon.px() + subLeadingKaon.px() + protonE.X() + protonW.X();
    double pYmiss = leadingKaon.py() + subLeadingKaon.py()  + protonE.Y() + protonW.Y();
    pTmiss = sqrt(pow(pXmiss,2) + pow(pYmiss,2));   
    bool flag = 0;
    if (pTmiss <= ExclusiveK0K0::PT_MISS) 
    {
        flag = 1;
    }
    return flag;
}


bool CheckNumberOfClusters(StUPCEvent *upcEvt, vector<StUPCTrack const*> &tracksWithTofHit, int &totalCluster)
{
    Int_t nTofHits = upcEvt->getNumberOfHits();           
    vector<Int_t> vTray;
    vector<Int_t> vTrayUniqueVector;
    vector<Int_t> vMmodule;
    
    for (Int_t i = 0; i < nTofHits; i++)
    {
        vTray.push_back(Int_t(upcEvt->getHit(i)->getTray()));
        vTrayUniqueVector.push_back(Int_t(upcEvt->getHit(i)->getTray()));
        vMmodule.push_back(Int_t(upcEvt->getHit(i)->getModule()));
    }

    sort(vTrayUniqueVector.begin(), vTrayUniqueVector.end());   
    auto last = unique(vTrayUniqueVector.begin(), vTrayUniqueVector.end());   
    vTrayUniqueVector.erase(last, vTrayUniqueVector.end()); 

    vector<vector<Int_t>> vModuleUniqueTray;
    for (int i = 0; i < vTrayUniqueVector.size(); i++)
    {
        vector<Int_t> vModuleUnique;
        for (int j = 0; j < nTofHits; j++)
        {
            if (vTrayUniqueVector[i] == vTray[j])
            {
                vModuleUnique.push_back(vMmodule[j]);
            }
        }
        vModuleUniqueTray.push_back(vModuleUnique);
    }

    // Reset totalCluster to ensure no carry-over
    totalCluster = 0; 

    // Loop over each unique tray
    for (int i = 0; i < vModuleUniqueTray.size(); i++)
    {
        vector<Int_t> vec = vModuleUniqueTray[i];  
        if (vec.empty()) continue;

        // Sort and deduplicate modules on this tray
        sort(vec.begin(), vec.end());   
        auto lastMod = unique(vec.begin(), vec.end());   
        vec.erase(lastMod, vec.end()); 

        // A tray with at least one hit inherently has 1 cluster
        int trayClusters = 1; 
        
        // Iterate through the sorted, unique modules
        for (size_t j = 1; j < vec.size(); j++)
        {
            // If the current module is not strictly adjacent to the previous one,
            // it breaks the contiguous chain and forms a new cluster.
            if (vec[j] != vec[j-1] + 1)
            {
                trayClusters++;
            }
        }
        
        totalCluster += trayClusters;
    }

    // Apply the exclusivity cut threshold
    bool flag = 0;
    if (totalCluster <= 2 * tracksWithTofHit.size() + 1)
    {
        flag = 1;
    }
    
    return flag;
}