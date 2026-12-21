#ifndef __SingleDiffractiveGeneralHadronFilter_h__
#define __SingleDiffractiveGeneralHadronFilter_h__

#include <vector>
#include <string>
#include "StarGenerator/FILT/StarFilterMaker.h"
#include "StarGenerator/EVENT/StarGenEvent.h"

class StarGenParticleMaster;
class StarGenParticle;
class StarGenEvent;

class SingleDiffractiveGeneralHadronFilter : public StarFilterMaker{
public:
    SingleDiffractiveGeneralHadronFilter();
    ~SingleDiffractiveGeneralHadronFilter();

    Int_t Filter(StarGenEvent* event);
private:
    ClassDef(SingleDiffractiveGeneralHadronFilter, 1)
};

#endif
