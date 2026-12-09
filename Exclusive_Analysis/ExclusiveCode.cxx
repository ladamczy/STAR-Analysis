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

 //NO kV0
/*void SeparateTracks(StUPCEvent *upcEvt, vector <StUPCTrack const*> &tracksWithTofHit, vector <StUPCTrack const*> &tracksWithoutTofHit, bool isMC, TH1D* HistNumWithTofTrakcs,TH1D* HistNumWithoutTofTrakcs)
{
    // 1. Sort tracks purely based on detector-level TOF matching for BOTH Data and MC.
    for (Int_t i = 0; i < upcEvt->getNumberOfTracks(); i++)
    {
        if (upcEvt->getTrack(i)->getFlag(StUPCTrack::kTof))  
        {
            tracksWithTofHit.push_back(upcEvt->getTrack(i));
        } 
        else
        {
            tracksWithoutTofHit.push_back(upcEvt->getTrack(i));
        }
    }

    // 2. Fill multiplicity histograms (applying BBC cuts exclusively for MC)
    if (isMC == 1)
    {
        Int_t BBCLEast = upcEvt->getBBCLargeEast();
        Int_t BBCLWest = upcEvt->getBBCLargeWest();
        
        // MC specific cut: suppress background by requiring quiet BBCs
        if (tracksWithoutTofHit.size() >= 2 && BBCLWest <= 52 && BBCLEast <= 52.0)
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

*/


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
      
        int histInd = std::min(static_cast<int>(tracksWithTofHit.size()) - 2, 3);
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

/* old one with segragation before quality cuts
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
*/
bool AreTofTracksGood(vector <StUPCTrack const*>  &tracksWithTofHit)
{
    // Strict Policy: Evaluate all tracks. Reject event if ANY track fails quality cuts.
    for (int i = 0; i < tracksWithTofHit.size(); i++)
    {
        StUPCTrack const* tempTrack = tracksWithTofHit[i];
        if (abs(tempTrack->getEta()) > ExclusiveK0K0::PION_ETA || 
            tempTrack->getPt() < ExclusiveK0K0::PION_PT || 
            tempTrack->getNhitsFit() < ExclusiveK0K0::N_FIT)
        {
            return false; 
        }
    }
    return true;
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

/*void GetBeamPar(StUPCEvent *upcEvt, double * beamPar, bool isMC)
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

}*/

void GetBeamPar(StUPCEvent *upcEvt, double *beamPar, bool isMC, vector<vector<double>> &fillPositionData)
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

        if (fillPositionData.size() >= 9 && !fillPositionData[0].empty())
        {
            int nFillNumber = upcEvt->getFillNumber();
            vector<double> mcBeam = GetBeamParameters(
                nFillNumber,
                fillPositionData[0], fillPositionData[1], fillPositionData[2],
                fillPositionData[3], fillPositionData[4], fillPositionData[5],
                fillPositionData[6], fillPositionData[7], fillPositionData[8]);

            if (mcBeam.size() == 4 &&
                !std::isnan(mcBeam[0]) && !std::isnan(mcBeam[1]) &&
                !std::isnan(mcBeam[2]) && !std::isnan(mcBeam[3]))
            {
                beamPar[0] = mcBeam[0]; // x0 [cm]
                beamPar[1] = mcBeam[1]; // y0 [cm]
                beamPar[2] = mcBeam[2]; // dx/dz [rad]
                beamPar[3] = mcBeam[3]; // dy/dz [rad]
            }
        }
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
       
        
            if (vPions3Sigma_TOF.size() != 2) {flag = false; return flag;} // jeżeli nie ma dwóch pionów z TOF - odrzucam przypadek
            if (vPions3Sigma_TOF[0]->getCharge() + vPions3Sigma_TOF[1]->getCharge() != 0 ) {flag = false; return flag;} // odrzucam przypadek jeżeli te piony nie są przecwincyh znaków
            //jednoznaczne dopasowanie na podstawie ładunnku
            int indexOtherPion;

            if (vProtons2Sigma_TOF[0]->getCharge() != vPions3Sigma_TOF[0]->getCharge()) // jeżeli proton i pion mają przeciwne znaki to tworzą lambdę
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
                if (track->getCharge()!=chargeOtherPion ) // jeżeli mają przeciwne ładunki 
                {
                    protonsOppoisteToPion_NOTOF.push_back(track);
                }
            }

            if (protonsOppoisteToPion_NOTOF.size() == 0 )  {flag = false; return flag;} // jeżeli isteniją protony bez TOF które mają przeciny ładunek do pionu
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

            // PODZIAŁ NA PRZYPADKI SUMY ŁADUNKU PROTONÓW
            if (sumProtonCharge == 0)
            {
                if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;} //czy istnieje trzeci ślad który jest pionem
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

                if (pionsOppositeToProton_NOTOF.size() == 0 ) {flag = false; return flag;} // jeżeli nie ma pionów o znaku przeciwnym do pozostałego protnu  - opóść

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
            
            else  // protony maja ten sam znak - ale można zachowa przypadek gdy przynajmniej jeden z nich jest pionem
            {   
                if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;} // odzucam przypadek gdy żaden z protonów nie może być pionem
                else if (vProtons2SigmaThatCanBePions_TOF.size() == 1) // przypadek gdy jest dokładnie jeden proton który może być pionem       
                {
                    StUPCTrack const * protonThatCanBePion = vProtons2SigmaThatCanBePions_TOF[0];
                    StUPCTrack const * protonThatCanNOTBePion = vProtons2SigmaThatCanNOTBePions_TOF[0];        
                    if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;}  // jeżeli nie ma pionu odrzucam przypadek
                    StUPCTrack const * pion = vPions3Sigma_TOF[0];
                    vFinalPions.push_back(pion); 
                    vFinalProtons.push_back(protonThatCanNOTBePion); //ONE MUSZĄ Z ZAŁOŻENIA MIEĆ PRZECIWNY ŁADUNEK MAM -1 LUB 1 sumaryczny
                    
                    if (vProtons2Sigma_NOTOF.size() == 0)   {flag = false; return flag;}         // jeżeli nie ma kandydatów na proton bez TOF opóść  - opóść

                    vector <StUPCTrack const *> protonsOppositeSignToPPion;
                    for (int i = 0; i <vProtons2Sigma_NOTOF.size(); i++)
                    {
                        StUPCTrack const * track = vProtons2Sigma_NOTOF[i];
                        if (track->getCharge()!=protonThatCanBePion->getCharge())
                        {
                            protonsOppositeSignToPPion.push_back(track);
                        }
                    }

                    if (protonsOppositeSignToPPion.size() == 0) {flag = false; return flag;} // jeżeli nie ma kandydatów na proton o dobrym ładunku to opóść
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

                else if (vProtons2SigmaThatCanBePions_TOF.size() == 2) // przypadek gdy jest dokładnie jeden proton który może być pionem       
                {
                    
          
                    if (vPions3Sigma_TOF.size() == 0)  {flag = false; return flag;} // jeżeli nie ma pionu prawdziewgo to bye bye.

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

                 
                    if (vOtherProtons.size() == 0 and vOtherPions.size() == 0)   {flag = false; return flag;}// nie ma komplemenatracyh pionow ani protonow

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
                
            } // nieparzysty ładunek dla 2 protonów mogących być pioniami
        }

        else if (vProtons2Sigma_TOF.size() == 3)
        {   
           
        
            // wszystkie TOF są protnami, czyli potzebuję przynajmniej jedneo pionu
            if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;}
            int sumCharge = vProtons2Sigma_TOF[0]->getCharge() +  vProtons2Sigma_TOF[1]->getCharge() +  vProtons2Sigma_TOF[2]->getCharge();
            if (vProtons2SigmaThatCanBePions_TOF.size() == 0) {flag = false; return flag;}

            else if (vProtons2SigmaThatCanBePions_TOF.size() == 1)
            {
                StUPCTrack const * pion = vProtons2SigmaThatCanBePions_TOF[0];
                StUPCTrack const * proton1 = vProtons2SigmaThatCanNOTBePions_TOF[0];
                StUPCTrack const * proton2 = vProtons2SigmaThatCanNOTBePions_TOF[1];
                                
                int sumCharge = pion->getCharge() + proton1->getCharge() + proton2->getCharge();


                 if (pion->getCharge() == sumCharge) // 1 1 -1 np. pion ma 1, to jest parowany z protonem -1,  czyli szukamy pionu bez tof o ładunku przeciwnym do sumarycznego! do pionu z TOF o ładu sum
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
                        if (vPions3Sigma_NOTOF.size() == 0) {flag = false; return flag;} // brak śladów bez TOF kótre mogłybyb być pionami 
                        vector <StUPCTrack const *> vPions3Sigma_NOTOF_GOODcharge;
                        
                        for (int i = 0; i < vPions3Sigma_NOTOF.size(); i++)
                        {
                            StUPCTrack const * track = vPions3Sigma_NOTOF[i];
                            if (track->getCharge() != sumCharge )
                            {
                                vPions3Sigma_NOTOF_GOODcharge.push_back(track);
                            }
                        }    
                        if (vPions3Sigma_NOTOF_GOODcharge.size() == 0) {flag = false; return flag;}  // jeżeli brak pionów bez TOF mających dobry ładunek                   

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
                        if (vProtons2Sigma_NOTOF.size() == 0) {flag = false; return flag;} // brak śladów bez TOF kótre mogłybyb być pionami 
                        vector <StUPCTrack const *> vProtons2Sigma_NOTOF_GOODcharge;
                        
                        for (int i = 0; i < vProtons2Sigma_NOTOF.size(); i++)
                        {
                            StUPCTrack const * track = vProtons2Sigma_NOTOF[i];
                            if (track->getCharge() != sumCharge )
                            {
                                vProtons2Sigma_NOTOF_GOODcharge.push_back(track);
                            }
                        } 
                        if (vProtons2Sigma_NOTOF_GOODcharge.size() == 0) {flag = false; return flag;}  // jeżeli brak pionów bez TOF mających dobry ładunek                   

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
    // PURPOSE
    // Reconstruct K0S K0S -> (pi+ pi-) (pi+ pi-) without allowing a
    // topology-failing, close-to-mK pairing to hide a valid alternative.
    //
    // The selection order is identical for ALL TOF multiplicities:
    //   1. Construct the allowed opposite-charge pion pairs.
    //   2. Keep only pairs that pass their applicable topology cuts.
    //   3. Combine two surviving pairs, requiring four DISTINCT tracks.
    //   4. Choose the combination minimizing
    //          (m1 - mK)^2 + (m2 - mK)^2.
    //   5. Return its daughter pointers, ordered [positive, negative].
    //
    // Taking sqrt(score) would give exactly the same ranking. No mass
    // window, missing-pT cut, or other event-level cut is applied here.
    // The caller remains responsible for those cuts.
    //
    // IMPORTANT: config must be the SAME configuration used by the caller
    // for its later cuts. Passing the active systematic variation here
    // allows a loosened topology cut to recover candidates as intended.
    // This is a reconstruction preselection: later topology cutflows and
    // topology N-minus-one plots are conditional on it. An unbiased N-minus-one
    // diagnostic needs a reconstruction run with the omitted cut disabled too.

    // A failed reconstruction always leaves both outputs empty, including
    // when the caller reuses output vectors from a previous event.
    vPosNegPionLeadingKaon.clear();
    vPosNegPionSubLeadingKaon.clear();

    // Keep this argument for compatibility with existing calls. Use ONLY
    // goodTracksWithoutTofHit as the non-TOF input: FindTracks has already
    // selected the complementary tracks by charge and track quality.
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

        // Always construct in [pi+, pi-] order, matching the objects that
        // the caller will reconstruct from the returned pointers.
        StUPCTrack const* positive = first->getCharge() > 0 ? first : second;
        StUPCTrack const* negative = first->getCharge() < 0 ? first : second;
        StUPCV0 kaon(positive, negative,
                     ExclusiveK0K0::MASS_PION, ExclusiveK0K0::MASS_PION,
                     1, 1, origin, beamPar, upcEvt->getMagneticField(), true);

        const double dcaDaughters = kaon.dcaDaughters();
        const double dcaBeam = kaon.DCABeamLine();
        // Despite its name, pointingAngleHypo() returns COS(angle).
        const double cosPA = kaon.pointingAngleHypo();
        const bool bothDaughtersHaveTof = nTofDaughters == 2;

        // The names ending in "4" refer to the fully TOF-matched kaon
        // cuts. They also apply to the two-TOF-daughter kaon in 3-TOF
        // events and to both kaons in 5-TOF events.
        const double dcaDaughtersCut = bothDaughtersHaveTof
            ? config.dcaDaughters4 : config.dcaDaughters23;
        const double dcaBeamCut = bothDaughtersHaveTof
            ? config.dcaBeamline4 : config.dcaBeamline23;

        // Reject non-finite reconstruction results explicitly. Inclusive
        // <= / >= boundaries match EventAnalyzer and EfficiencyCorrection.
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

        // Only topology-passing pairs enter mass ranking. There is no
        // preference for a mass until after the topology decision above.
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

    // Allowed daughter compositions, preserving the original analysis:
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

        // Strict < retains the first encountered combination on an exact
        // tie. This is deterministic for a fixed input track ordering.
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

    // Every combination may have failed topology or shared a track.
    // Never index an empty candidate vector or return a partial solution.
    if (!found)
        return false;

    // Preserve the caller's existing meaning of the output names:
    //   * 3 TOF: "leading" is the TWO-TOF-daughter kaon, even if its pT is
    //     smaller. Later event-level cuts rely on this TOF-based convention.
    //     bestFirst is already the fully matched kaon in this branch.
    //   * 2/4/5 TOF: both kaons have equal TOF content, so "leading" is
    //     the larger-pT kaon. On equal pT, retain their enumeration order.
    if (nTof != 3 && bestSecond.pt > bestFirst.pt)
        std::swap(bestFirst, bestSecond);

    // Each successful output has exactly two daughters in [pi+, pi-] order.
    // The function returns pointers to existing tracks and owns no tracks.
    vPosNegPionLeadingKaon = {bestFirst.positive, bestFirst.negative};
    vPosNegPionSubLeadingKaon = {bestSecond.positive, bestSecond.negative};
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
