// Create pythia eP collisions and save to HepMC
// based on example/main36.cc

#include "Pythia8/Pythia.h"
#include "Pythia8/BeamShape.h"
#include "Pythia8Plugins/HepMC3.h"
#include "HepMC3/WriterAscii.h"
#include "HepMC3/WriterAsciiHepMC2.h"
#include "HepMC3/WriterRootTree.h"
#include "HepMC3/GenRunInfo.h"
#include "HepMC3/Attribute.h"
#include "eicBeamShape.h"


#include<iostream>
using std::cout;
using std::cerr;
using std::endl;

#include<memory>
#include<string>
using std::string;

#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"

using namespace Pythia8;

void add_beam_config_to_run_info(const std::shared_ptr<HepMC3::GenRunInfo>& run_info,
                                  const std::shared_ptr<eicBeamShape>& beam_shape) {
  run_info->add_attribute("eic_div_acc", std::make_shared<HepMC3::IntAttribute>(beam_shape->getDivAcc()));
  run_info->add_attribute("eic_ion_beam_energy", std::make_shared<HepMC3::DoubleAttribute>(beam_shape->getIonBeamEnergy()));
  run_info->add_attribute("eic_lepton_beam_energy", std::make_shared<HepMC3::DoubleAttribute>(beam_shape->getLeptonBeamEnergy()));
  run_info->add_attribute("eic_crossing_angle", std::make_shared<HepMC3::DoubleAttribute>(beam_shape->getXAngle()));
  run_info->add_attribute("eic_crossing_angle_y", std::make_shared<HepMC3::DoubleAttribute>(beam_shape->getXAngleY()));
}

int main(int argc, char* argv[])
{
  if(argc != 8)
    {
      cerr << "Wrong number of arguments" << endl;
      cerr << "program.exe steer configuration hadronE leptonE xangle out.hist.root out.hepmc3.tree.root (or out.hepmc3 for text)" << endl;
      exit(EXIT_FAILURE);
    }

  const int config = atoi(argv[2]);
  const double hadE = atof(argv[3]);
  const double lepE = atof(argv[4]);
  const double xing = atof(argv[5]);
  const char* rootOut = argv[6];
  const char* hepmcOut = argv[7];

  cout << "Steering File = " << argv[1] << endl;
  if(config == 1) cout << "Configuration = High Divergence" << endl;
  if(config == 2) cout << "Configuration = High Acceptance" << endl; 
  if(config == 3) cout << "Ion Running" << endl;
  cout << "Hadron Energy = " << hadE << endl;
  cout << "Lepton Energy = " << lepE << endl;
  cout << "Beam Crossing Angle (Radians) = " << xing << endl;
  cout << "Root Output = " << rootOut << endl;
  cout << "HepMC Output = " << hepmcOut << endl;

  // Open Root File
  TFile *ofile = TFile::Open(rootOut,"recreate");

  // Histos
  TH1D *q2Hist = new TH1D("q2Hist","",200,-5.,5.);
  TH1D *xHist = new TH1D("xHist","",200,-9.,1.);
  TH1D *yHist = new TH1D("yHist","",1000,-5.,0.);
  TH2D *phaseSpaceHist = new TH2D("phaseSpaceHist","",200,-9.,1.,200,-5.,5.);

  TH1D *atan2PxPz1Hist = new TH1D("atan2PxPz1","",2500,-0.05,0.05);
  TH1D *atan2PyPz1Hist = new TH1D("atan2PyPz1","",2500,-0.01,0.01);
  TH1D *atan2PxPz2Hist = new TH1D("atan2PxPz2","",2500,-0.01,0.01);
  TH1D *atan2PyPz2Hist = new TH1D("atan2PyPz2","",2500,-0.01,0.01);

  TH2D *vtxYvsX = new TH2D("vtxYvsX","Vertex Y vs X;X [mm];Y [mm]",5000,-5.0,5.0,5000,-5.0,5.0);
  TH2D *vtxXvsT = new TH2D("vtxXvsT","Vertex X vs T;T [mm];X [mm]",5000,-500.0,500.0,5000,-5.0,5.0);
  TH2D *vtxXvsZ = new TH2D("vtxXvsZ","Vertex X vs Z;Z [mm];X [mm]",5000,-500.0,500.0,5000,-5.0,5.0);
  TH2D *vtxYvsZ = new TH2D("vtxYvsZ","Vertex Y vs Z;Z [mm];Y [mm]",5000,-500.0,500.0,5000,-5.0,5.0);
  TH2D *vtxTvsZ = new TH2D("vtxTvsZ","Interaction Time Vs Z-vertex;Z [mm];T [mm]",5000,-500.0,500.0,5000,-500.0,500.0);


  // Interface for conversion from Pythia8::Event to HepMC event.
  HepMC3::Pythia8ToHepMC3 topHepMC;

  // Set Up Pythia Event
  Pythia8::Pythia p8;
  Pythia8::Event &event = p8.event;

  // A class to generate beam parameters according to own parametrization.
  auto myBeamShape = make_shared<eicBeamShape>(config,hadE,lepE,xing);

  // Hand pointer to Pythia.
  // If you comment this out you get internal Gaussian-style implementation.
  p8.setBeamShapePtr(myBeamShape);

  // Read in Steering File & Make Other Settings
  p8.readFile(argv[1]);
  p8.readString("Main:timesAllowErrors = 10000"); // allow more errors, eP is brittle

  // Initialize Pythia
  p8.init();

  // Add beam configuration to HepMC run info
  auto run_info = std::make_shared<HepMC3::GenRunInfo>();
  add_beam_config_to_run_info(run_info, myBeamShape);

  // Specify file where HepMC events will be stored.
  // A name that ends in .root gives a ROOT tree (.hepmc3.tree.root), any other name HepMC3 text.
  const string hepmcName = hepmcOut;
  const bool writeTree = hepmcName.size() > 5 && hepmcName.compare(hepmcName.size() - 5, 5, ".root") == 0;
  if(writeTree)
    {
      // WriterRootTree crashes if it cannot open its file, so try first
      std::unique_ptr<TFile> test(TFile::Open(hepmcOut,"recreate"));
      if(!test || test->IsZombie())
	{
	  cerr << "Cannot write " << hepmcName << endl;
	  exit(EXIT_FAILURE);
	}
    }
  std::unique_ptr<HepMC3::Writer> hepmc_io;
  if(writeTree) hepmc_io = std::make_unique<HepMC3::WriterRootTree>(hepmcName, run_info);
  else hepmc_io = std::make_unique<HepMC3::WriterAscii>(hepmcName, run_info);
  //hepmc_io = std::make_unique<HepMC3::WriterAsciiHepMC2>(hepmcName, run_info); // Write in HepMC2 Format for Delphes
  if(hepmc_io->failed())
    {
      cerr << "Cannot write " << hepmcName << endl;
      exit(EXIT_FAILURE);
    }
  ofile->cd(); // the tree writer opens its own ROOT file

  // Run
  int nevents = p8.mode("Main:numberOfEvents");
  if(nevents > 10000)
    {
      //cout << "Limit nEvents to < 10000 due to size of HepMC file" << endl;
      //exit(EXIT_FAILURE);
    }
  for(int ev=0; ev<nevents; ev++)
    {
      if(!p8.next()) continue;
      // p8.event.list();

      atan2PxPz1Hist->Fill(TMath::ATan2(p8.process[1].px(),p8.process[1].pz()));
      atan2PyPz1Hist->Fill(TMath::ATan2(p8.process[1].py(),p8.process[1].pz()));
      atan2PxPz2Hist->Fill(TMath::ATan2(p8.process[2].px(),(-1.0)*p8.process[2].pz()));
      atan2PyPz2Hist->Fill(TMath::ATan2(p8.process[2].py(),(-1.0)*p8.process[2].pz()));

      vtxYvsX->Fill(p8.process[0].xProd(),p8.process[0].yProd());
      vtxXvsT->Fill(p8.process[0].tProd(),p8.process[0].xProd());
      vtxXvsZ->Fill(p8.process[0].zProd(),p8.process[0].xProd());
      vtxYvsZ->Fill(p8.process[0].zProd(),p8.process[0].yProd());
      vtxTvsZ->Fill(p8.process[0].zProd(),p8.process[0].tProd());

      // Four-momenta of proton, electron, virtual photon/Z^0/W^+-.
      Pythia8::Vec4 pProton = event[1].p();
      Pythia8::Vec4 peIn    = event[4].p();
      Pythia8::Vec4 peOut   = event[6].p();
      Pythia8::Vec4 pPhoton = peIn - peOut;

      // Q2, W2, Bjorken x, y.
      double Q2    = - pPhoton.m2Calc();
      double W2    = (pProton + pPhoton).m2Calc();
      double x     = Q2 / (2. * pProton * pPhoton);
      double y     = (pProton * pPhoton) / (pProton * peIn);

      // Event Level
      q2Hist->Fill(std::log10(Q2));
      xHist->Fill(std::log10(x));
      yHist->Fill(std::log10(y));
      phaseSpaceHist->Fill(std::log10(x),std::log10(Q2));

      // Construct new empty HepMC event and fill it.
      HepMC3::GenEvent hepmcevt;
      topHepMC.fill_next_event( p8, &hepmcevt );
      
      // Write the HepMC event to file.
      hepmc_io->write_event(hepmcevt);
    }

  hepmc_io->close();

  // List Statistics  
  p8.stat();
  
  // Write and Close Root File
  ofile->Write();
  ofile->Close();
  // Done.
  return 0;

					  
}
