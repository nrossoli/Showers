#include <filesystem>

EdbVertexRec * vertexrec;
EdbEDA *gEDA;

namespace VERTEX_PAR
{
  float DZmax = 3000.;
  //float ProbMinV   = 0.0001;  // minimum acceptable probability for chi2-distance between tracks
  float ProbMinV   = 0.01;
  float ImpMax     = 15.;    // maximal acceptable impact parameter [microns] (for preliminary check)
  bool  UseMom     = false;  // use or not track momentum for vertex calculations
  bool  UseSegPar  = true;  // use only the nearest measured segments for vertex fit (as Neuchatel)
  int   QualityMode= 0;      // vertex quality estimation method (0:=Prob/(sigVX^2+sigVY^2); 1:= inverse average track-vertex distance)
}

TObjArray* ReadShowers(const char* filename="showers.root") {
  
    cout << "ReadShowers()    Reading showers from " << filename << endl;

    TFile *f = TFile::Open(filename);
    if(!f || f->IsZombie()) {
        ::Error("ReadShowers", "Cannot open file %s", filename);
        return nullptr;
    }

    TTree *tree = (TTree*) f->Get("showers");
    if(!tree) {
        ::Error("ReadShowers", "Tree 'showers' not found in file");
        f->Close();
        return nullptr;
    }

    int shid=0, ntracks=0, sizeb=0;
    tree->SetBranchAddress("shid",    &shid);
    tree->SetBranchAddress("ntracks", &ntracks);
    tree->SetBranchAddress("sizeb",   &sizeb);

    TClonesArray *tracks_array = new TClonesArray("EdbTrackP");
    tree->SetBranchAddress("t", &tracks_array);

    const Long64_t nentries = tree->GetEntries();
    cout << "ReadShowers()    Found " << nentries << " showers" << endl;

    TObjArray *showers_out = new TObjArray();
    showers_out->SetOwner(kTRUE); // owns the per-shower TObjArray containers

    for(Int_t ientry=0; ientry<nentries; ++ientry) {
        tree->GetEntry(ientry);

        const int nsh = ntracks;

        TObjArray *shower_tracks = new TObjArray();
        shower_tracks->SetOwner(kTRUE); // owns the EdbTrackP copies we will add

        for(int it=0; it<nsh; ++it) {
            EdbTrackP *trk_original = (EdbTrackP*) tracks_array->At(it);
            if(!trk_original) continue;

            EdbTrackP *newtrk = new EdbTrackP(*trk_original);

            shower_tracks->Add(newtrk);
        }

        showers_out->Add(shower_tracks);
    }

    f->Close();
    delete tracks_array;

    cout << "ReadShowers()    Done." << endl;
    return showers_out;
}



void MC_DrawShower(bool vertexopt = true) {
    TString lab = "CERN";
    int run = 1;
    int brick = 143;
    int cell = 84;
    int cellx = (cell % 18 + 1)*10;
    int celly = (cell / 18 + 1)*10;
    //int cellx = 170;
    //int celly = 100;
    int showerid = 9;
    //int showerid = 47;
    //selected vertices to be drawn
    //EDA tracks loading and initialization
    //TCut vcut = Form("n>2 && flag<2 && vz>-74000 && vz<0 && abs(vx-%i)<500 && abs(vy-%i)<500", xcenter, ycenter);
    
    //no matching
    TString showerfile = TString::Format("root:://eosuser.cern.ch//eos/user/n/nrossoli/nuecc_muon1.3E5/b000021/from_1080_to_1089/b000021/ShowerRecLib/showers.secondcuts.root");
    //matching
    //TString showerfile = TString::Format("root:://eosuser.cern.ch//eos/user/n/nrossoli/nuecc_muon1.3E5/b000021/from_1080_to_1089/b000021/ShowerRecLib/showers.matching.smear.trange.root");
    //TString path = TString::Format("/eos/experiment/sndlhc/emulsionData/emureco_%s/RUN1/b000123/cells/cell_%i_%i/b000123", lab.Data(), cellx, celly);
    //TString trackfile = TString::Format("%s/b%06i.0.0.0.trk.root", path.Data(), brick);
    //TString vertexfile = TString::Format("%s/b%06i.0.0.0.vtx.discimp.root", path.Data(), brick);
    TCut cutentries = "sizeb>0";

    TObjArray* showers = ReadShowers(showerfile);
    cout << "\nTotal showers read: " << showers->GetEntries() << "\n";

    TObjArray* shower_to_print = (TObjArray*) showers->At(showerid);
    EdbTrackP* injector = (EdbTrackP*) shower_to_print->At(0);
    int vertexid = injector->DZ();
    int mcevent = injector->MCEvt();

    const int nvertices = 1;
    int vertexlist[nvertices] = {vertexid};

    TCut vcut = Form("vID==%i",vertexlist[0]);
    //TString vertexfile = TString::Format("root:://eosuser.cern.ch//eos/user/n/nrossoli/bricks.28_11/b000121/cells/cell_%i_%i/b%06i/b%06i.0.0.0.vtx.discimp.root", cellx, celly, brick, brick); //you have to move this after you get the mcevent or the vertex
    //no matching
    TString vertexfile = TString::Format("root:://eospublic.cern.ch//eos/experiment/sndlhc/MonteCarlo/FEDRA/nuecc/nuecc_muon1.3E5/b000021/b000021.0.0.1089.vtx.root"); //you have to move this after you get the mcevent or the vertex
    //matching
    //TString vertexfile = TString::Format("root:://eosuser.cern.ch//eos/user/n/nrossoli/bricks.28_11/RUN1/b000143/cells/cell_%i_%i/b%06i/ShowerRec/b43.Vertex.10Feb2026.useset.root", cellx, celly, brick, brick); //you have to move this after you get the mcevent or the vertex

    using namespace VERTEX_PAR;

    map<int, EdbTrackP*> trackmap;

    TObjArray *sarr = new TObjArray();
    TObjArray *tarr = new TObjArray();
    TObjArray *drawnvertices = new TObjArray();


    EdbDataProc *dproc = new EdbDataProc();
    EdbPVRec *ali = new EdbPVRec(); 
    EdbScanCond *scancond = new EdbScanCond();
    ali->SetScanCond(scancond);

    EdbVertexRec *vertexrec = new EdbVertexRec();
    vertexrec->SetPVRec(ali); 
    vertexrec->eDZmax=DZmax;  
    vertexrec->eProbMin=ProbMinV; 
    vertexrec->eImpMax=ImpMax; 
    vertexrec->eUseMom=UseMom; 
    vertexrec->eUseSegPar=UseSegPar;
    vertexrec->eQualityMode=QualityMode;

    dproc->ReadVertexTree(*vertexrec, vertexfile, vcut);
    TObjArray *vertices = ali->eVTX;
    TString dummyfile = TString::Format("root:://eosuser.cern.ch//eos/user/n/nrossoli/nuecc_muon1.3E5/b000021/from_1080_to_1089/b000021/ShowerRecLib/b21.Tracks.NoPure.root"); //you have to move this after you get the mcevent or the vertex
    gEDA = new EdbEDA((char*) dummyfile.Data(),-1,"ROOT.TMath.Abs(t.X() - 161749.34)<1000 && ROOT.TMath.Abs(t.Y()-136910.51)<100 && t.Z() > -61863.94-300",kFALSE);

    
    for (int i = 0; i<vertices->GetEntries(); i++) {
        EdbVertex *vertex = (EdbVertex*)vertices->At(i);
        int vID = vertex->ID();

        cout << "vID" << vID << endl;
        //EdbVertex *vertex = dproc->GetVertexFromTree(*vertexrec, vertexfilename.c_str(), vID); //take the vertices id given before frome the input file vertextree
        vertex->SetXYZ(vertex->VX(),vertex->VY(),vertex->VZ()); //EDA USES X(), NOT VX(). Here I want the display to match my coordinates (voglio che il display matchi con le coordinate del rivelatore)
        drawnvertices->Add(vertex);  // fill the array with edbvertex objects
        for (int itrk = 0; itrk < vertex->N(); itrk++){
            EdbTrackP* trk =  vertex->GetTrack(itrk);
            //if (trk->ID()==428307 || trk->ID()==428290) continue;
            if (trk->ID()==428290) continue;
            gEDA->GetTrackSet("SB")->AddTrack(trk); //Taken tracks from vertices
            tarr->Add(trk);
        }
    }
    
    
    cout<<"Drawing shower nr "<<showerid<<endl;
    for (int itrk = 0; itrk < shower_to_print->GetEntries(); itrk++) {
        EdbTrackP* track = (EdbTrackP*) shower_to_print->At(itrk);
        if (track->N() == 2) continue; //not to print two segment tracks (to make a comparison with the matching file where i am not selecting them)
        if (itrk == 0) {
            gEDA->GetTrackSet("BT")->SetTrackAttribute(kGreen);
            gEDA->GetTrackSet("BT")->AddTrack(track);
        }
        else {
            gEDA->GetTrackSet("SF")->SetTrackAttribute(-1);
            gEDA->GetTrackSet("SF")->AddTrack(track);
        }
    }
        
    
    ali->eVTX = drawnvertices;
    ali->eTracks = tarr;
    for (int ivtx = 0; ivtx < ali->eVTX->GetEntries(); ivtx++){
        EdbVertex* vtx = (EdbVertex*) ali->eVTX->At(ivtx);
        gEDA->GetVertexSet()->AddVertex(vtx);
    }
    
    gEDA->GetTrackSet("BT")->SetColorMode(kGreen);
    gEDA->GetTrackSet("SF")->SetColorMode(kCOLOR_BY_PLATE);
    //gEDA->GetTrackSet("BT")->SetColorMode();
    gEDA->Run();
    //DrawVertexList(nvertices, vertexlist);
    
        
}
