#include <top/G4_Beamline.C>
#include <top/G4_Target.C>
#include <top/G4_InsensitiveVolumes.C>
#include <top/G4_SensitiveDetectors.C>
R__LOAD_LIBRARY(libdimu_ana_rus)
R__LOAD_LIBRARY(libfun4all)
R__LOAD_LIBRARY(libPHPythia8)
R__LOAD_LIBRARY(libg4detectors)
R__LOAD_LIBRARY(libg4testbench)
R__LOAD_LIBRARY(libg4eval)
R__LOAD_LIBRARY(libg4dst)
R__LOAD_LIBRARY(libdptrigger)
R__LOAD_LIBRARY(libembedding)
R__LOAD_LIBRARY(libevt_filter)
R__LOAD_LIBRARY(libktracker)
R__LOAD_LIBRARY(libSQPrimaryGen)
R__LOAD_LIBRARY(fun4all_rus_file_manager)


using namespace std;

// With count_only_good_events=true:
//   nevent = number of ACCEPTED events you want (e.g. 100)
//   Fun4All runs as many Pythia events as needed to collect nevent accepted pairs.
//   The mixer generates mix_per_event=10 pairs per Pythia event, so the pool
//   stays full and acceptance losses are automatically compensated.
//
//   Typical usage:
//     root -b -q 'Fun4Sim.C(100)'   → 100 accepted background dimuon events
//     root -b -q 'Fun4Sim.C(1000)'  → 1000 accepted background dimuon events
int Fun4Sim(const int nevent = 100)
{
	const double target_coil_pos_z = -300;
	const int nmu = 1;
	int embedding_opt = 0;
	const bool legacy_rec_container = true;

	const bool do_collimator = true;
	const bool do_target = true;
	const bool do_e1039_shielding = true;
	const bool do_fmag = true;
	const bool do_kmag = true;
	const bool do_absorber = true;
	const bool do_dphodo = true;
	const bool do_station1DC = false;       //station-1 drift chamber should be turned off by default

	const double target_l = 7.9; //cm
	const double target_z = (7.9-target_l)/2.; //cm
	const int use_g4steps = 1;

	const double FMAGSTR = -1.044;
	const double KMAGSTR = -1.025;

	//! Particle generator flag.  Only one of these must be true.
	const bool gen_pythia8  = true;
	const bool read_hepmc   = false;
    const bool SQ_vtx_gen = true;   // important if you want per-generator independent vertices

	recoConsts *rc = recoConsts::instance();
	rc->set_IntFlag("RUNNUMBER", 5433); /// The geometry is selected based on run number.
	rc->set_DoubleFlag("FMAGSTR", FMAGSTR);
	rc->set_DoubleFlag("KMAGSTR", KMAGSTR);
	rc->set_DoubleFlag("SIGX_BEAM", 0.3);
	rc->set_DoubleFlag("SIGY_BEAM", 0.3);
	rc->set_DoubleFlag("Z_UPSTREAM", -700.);

	if(SQ_vtx_gen) { // cf. SQPrimaryVertexGen
		rc->set_CharFlag("VTX_GEN_MATERIAL_MODE", "Target"); // All, Target, Dump, TargetDumpGap or Manual
		//rc->set_CharFlag("VTX_GEN_MATERIAL_MODE", "Manual"); // All, Target, Dump, TargetDumpGap or Manual
		//rc->set_DoubleFlag("VTX_GEN_Z_START",-670.0); // For "Manual"
		//rc->set_DoubleFlag("VTX_GEN_Z_STOP" , -620.0); // For "Manual"
	}
	rc->Print();

	GeomSvc *geom_svc = GeomSvc::instance();
	Fun4AllServer *se = Fun4AllServer::instance();
	se->Verbosity(0);


    /*
    // ---------------------------
    // 1) Generator: ONE PHPythia8
    // ---------------------------
    PHPythia8* p8 = new PHPythia8();

    // Use ONE config. If you want both DY and J/psi “channels” present,
    // the simplest is: use J/psi config and let mixer tag DY-like as "not from charmonium".
    // (Better later: make a combined cfg, but start simple.)
    p8->set_config_file("phpythia8_comb.cfg");   // start here
    //p8->set_config_file("phpythia8_Jpsi.cfg");   // start here
     //p8->set_config_file("phpythia8_DY.cfg");  // alternative start

    if (SQ_vtx_gen) p8->enableLegacyVtxGen();
    else p8->set_vertex_distribution_mean(0, 0, target_coil_pos_z, 0);

    p8->set_embedding_id(1);
    se->registerSubsystem(p8);

    // Optional: keep some trigger cuts if you want
    //p8->set_trigger_AND();
    p8->set_trigger_OR();

    PHPy8ParticleTrigger* trg_mup = new PHPy8ParticleTrigger();
    trg_mup->AddParticles("-13");
    trg_mup->SetPzHighLow(120, 15);
    p8->register_trigger(trg_mup);

    PHPy8ParticleTrigger* trg_mum = new PHPy8ParticleTrigger();
    trg_mum->AddParticles("13");
    trg_mum->SetPzHighLow(120, 15);
    p8->register_trigger(trg_mum);
*/
// Generator 1: Drell-Yan
    



    /*
	    // --- DY ---
    PHPythia8* p8_dy = new PHPythia8();
    //p8_dy->save_integrated_luminosity(false);
    p8_dy->set_config_file("phpythia8_DY.cfg");
    if (SQ_vtx_gen) p8_dy->enableLegacyVtxGen();
    else p8_dy->set_vertex_distribution_mean(0, 0, target_coil_pos_z, 0);
    p8_dy->set_embedding_id(1);
    p8_dy->set_trigger_OR();
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("-13"); t->SetPzHighLow(120,15); p8_dy->register_trigger(t); }
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("13");  t->SetPzHighLow(120,15); p8_dy->register_trigger(t); }
    se->registerSubsystem(p8_dy);

    // --- J/psi (charmonium) ---
    PHPythia8* p8_jpsi = new PHPythia8();
	p8_jpsi->save_integrated_luminosity(false);
    p8_jpsi->set_config_file("phpythia8_Jpsi_direct.cfg");
    if (SQ_vtx_gen) p8_jpsi->enableLegacyVtxGen();
    else p8_jpsi->set_vertex_distribution_mean(0, 0, target_coil_pos_z, 0);
    p8_jpsi->set_embedding_id(2);
    p8_jpsi->set_trigger_OR();
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("-13"); t->SetPzHighLow(120,15); p8_jpsi->register_trigger(t); }
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("13");  t->SetPzHighLow(120,15); p8_jpsi->register_trigger(t); }
    se->registerSubsystem(p8_jpsi);

    //hadronic
    PHPythia8* p8_had = new PHPythia8();
	p8_had->save_integrated_luminosity(false);
    p8_had->set_config_file("phpythia8_had.cfg");
    if (SQ_vtx_gen) p8_had->enableLegacyVtxGen();
    else p8_had->set_vertex_distribution_mean(0, 0, target_coil_pos_z, 0);
    p8_had->set_embedding_id(3);
    p8_had->set_trigger_OR();
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("-13"); t->SetPzHighLow(120,15); p8_had->register_trigger(t); }
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("13");  t->SetPzHighLow(120,15); p8_had->register_trigger(t); }
    se->registerSubsystem(p8_had);

    */
	
    PHPythia8* p8 = new PHPythia8();
    //p8->set_config_file("phpythia8_had.cfg");
    //p8->set_config_file("phpythia8_DY.cfg");
    p8->set_config_file("phpythia8_comb.cfg");
    if (SQ_vtx_gen) p8->enableLegacyVtxGen();
    else p8->set_vertex_distribution_mean(0, 0, target_coil_pos_z, 0);
    p8->set_embedding_id(1);
    p8->set_trigger_OR();
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("-13"); t->SetPzHighLow(120,15); p8->register_trigger(t); }
    { PHPy8ParticleTrigger* t = new PHPy8ParticleTrigger(); t->AddParticles("13");  t->SetPzHighLow(120,15); p8->register_trigger(t); }
    se->registerSubsystem(p8);

   
    RandomMuonMixer* mix = new RandomMuonMixer("mix");
    mix->SetInputEmbeddingID(1);  // the HepMC embedding ID you read from
    mix->SetMode(RandomMuonMixer::Mode::ANY_DIFFERENT_EVENT);

    mix->SetPzRange(15., 120.);
    mix->SetMinMass(1.5);
    mix->SetMinPzSum(50.0);

    mix->SetVtxZRange(-310.0, 0.0);
    mix->SetBendRangePos(-0.15, 0.05);
    mix->SetBendRangeNeg(-0.05, 0.15);
    mix->SetEmbedFlag(1);
    mix->SetPreFillMode(true);
    mix->SetPoolMax(600);        // headroom
    mix->SetPreFillTarget(500);  // 500 mu+ AND 500 mu-
    mix->SetWarmUpEvents(0);
    mix->SetMaxPerEvent(2);     // keep more muons per generator event
    mix->SetMixingsPerEvent(1);  // 1 dimuon per Fun4All event
    mix->SetTargetMixedCount(0); // if implemented; otherwise run 250k events
    mix->EnableDebug(true);
    mix->SetDebugEvery(100);
    se->registerSubsystem(mix);




	// Fun4All G4 module
	PHG4Reco *g4Reco = new PHG4Reco();
	//PHG4Reco::G4Seed(123);
	g4Reco->set_field_map();
	// size of the world - every detector has to fit in here
	g4Reco->SetWorldSizeX(1000);
	g4Reco->SetWorldSizeY(1000);
	g4Reco->SetWorldSizeZ(5000);
	// shape of our world - it is a tube
	g4Reco->SetWorldShape("G4BOX");
	// this is what our world is filled with
	g4Reco->SetWorldMaterial("G4_AIR"); //G4_Galactic, G4_AIR
	// Geant4 Physics list to use
	g4Reco->SetPhysicsList("FTFP_BERT");

	// insensitive elements of the spectrometer
	SetupInsensitiveVolumes(g4Reco, do_e1039_shielding, do_fmag, do_kmag, do_absorber);

	// collimator, targer and shielding between target and FMag
	SetupBeamline(g4Reco, do_collimator, target_coil_pos_z - 302.36); // Is the position correct??

	if (do_target) {
		SetupTarget(g4Reco, target_coil_pos_z, target_l, target_z, use_g4steps);
	}

	// sensitive elements of the spectrometer
	SetupSensitiveDetectors(g4Reco, do_dphodo, do_station1DC);

	se->registerSubsystem(g4Reco);

	// save truth info to the Node Tree
	PHG4TruthSubsystem *truth = new PHG4TruthSubsystem();
	g4Reco->registerSubsystem(truth);

	// digitizer
	SQDigitizer *digitizer = new SQDigitizer("DPDigitizer", 0);
	//digitizer->Verbosity(99);
	digitizer->set_enable_st1dc(do_station1DC);    // these two lines need to be in sync with the parameters used
	digitizer->set_enable_dphodo(do_dphodo);       // in the SetupSensitiveVolumes() function call above
	se->registerSubsystem(digitizer);

	se->registerSubsystem(new TruthNodeMaker());

	//Apply additonal cut after event generation
        //MuonTrackFilter* muon_filter = new MuonTrackFilter();
        //muon_filter->SetAngleThreshold(0.0, 50.0); //in degree
        //se->registerSubsystem(muon_filter);
	/// Save only events that are in the geometric acceptance.



	SQGeomAcc* geom_acc = new SQGeomAcc();
	geom_acc->SetMuonMode(SQGeomAcc::PAIR); // PAIR, PAIR_TBBT, SINGLE, SINGLE_T, etc.
	//geom_acc->SetMuonMode(SQGeomAcc::PAIR_TBBT); // PAIR, PAIR_TBBT, SINGLE, SINGLE_T, etc.
	geom_acc->SetPlaneMode(SQGeomAcc::HODO_CHAM); // HODO, CHAM or HODO_CHAM
	geom_acc->SetNumOfH1EdgeElementsExcluded(4); // Exclude 4 elements at H1 edges
	se->registerSubsystem(geom_acc);

	// Make SQ nodes for truth info
	se->registerSubsystem(new TruthNodeMaker());
	// embedding
	if(embedding_opt == 1) {
		SRawEventEmbed *embed = new SRawEventEmbed("SRawEventEmbed");
		embed->set_in_name("digit_016070_R007.root");
		embed->set_in_tree_name("save");
		embed->set_trigger_bit((1<<0));
		//embed->set_in_name("random_run3a_1.root");
		//embed->set_in_tree_name("mb");
		//embed->set_trigger_bit((1<<7));
		embed->Verbosity(0);
		se->registerSubsystem(embed);
	}

	// Trigger Emulator
	DPTriggerAnalyzer* dptrigger = new DPTriggerAnalyzer();
	dptrigger->set_road_set_file_name("$E1039_RESOURCE/trigger/trigger_67.txt");
	se->registerSubsystem(dptrigger);

	// Event Filter
	//EvtFilter *evt_filter = new EvtFilter();
	//evt_filter->Verbosity(10);
	//evt_filter->set_trigger_req(1<<5);
	//se->registerSubsystem(evt_filter);
	// Tracking module
	// input - we need a dummy to drive the event loop
	SQReco* reco = new SQReco();
	reco->Verbosity(1);
	reco->set_legacy_rec_container(false); 
	reco->set_geom_file_name((string)gSystem->Getenv("E1039_RESOURCE") + "/geometry/geom_run005433.root");
	reco->set_enable_KF(true);
	reco->setInputTy(SQReco::E1039);
	reco->setFitterTy(SQReco::KFREF);
	reco->set_evt_reducer_opt("none");
	reco->set_enable_eval_dst(true);
	for (int ii = 0; ii <= 3; ii++) reco->add_eval_list(ii);
	reco->set_enable_eval(true);
	se->registerSubsystem(reco);

	SQVertexing* vtx = new SQVertexing();
	vtx->Verbosity(1);
	se->registerSubsystem(vtx);

	if(read_hepmc) {
		Fun4AllHepMCInputManager *in = new Fun4AllHepMCInputManager("HEPMCIN");
		in->Verbosity(10);
		in->set_vertex_distribution_mean(0,0,target_coil_pos_z,0);
		se->registerInputManager(in);
		in->fileopen("hepmcout.txt");
	} else {
		Fun4AllInputManager *in = new Fun4AllDummyInputManager("DUMMY");
		se->registerInputManager(in);
	}

	///////////////////////////////////////////
	// Output
	///////////////////////////////////////////

    Fun4AllRUSOutputManager* tree = new Fun4AllRUSOutputManager();
    tree->SetTreeName("tree");
    tree->SetFileName("RUS_out.root");
    se->registerOutputManager(tree);

	// DST output manager
    Fun4AllDstOutputManager *out = new Fun4AllDstOutputManager("DSTOUT", "DST.root");
	se->registerOutputManager(out);

	//if(gen_pythia8 && !read_hepmc) {
	//  Fun4AllHepMCOutputManager *out = new Fun4AllHepMCOutputManager("HEPMCOUT", "hepmcout.txt");
	//  out->set_embedding_id(1);
	//  se->registerOutputManager(out);
	//}

	DimuAnaRUS* dimuAna = new DimuAnaRUS();
    dimuAna->SetTreeName("tree");
	dimuAna->SetMCTrueMode(true);
    dimuAna->SetOutputFileName("RUS.root");
    dimuAna->SetSaveOnlyDimuon(true);
    dimuAna->SetRecoMode(true);
    dimuAna->SetRecoDimuMode(true);
    dimuAna->EnableSQHit(true);
    se->registerSubsystem(dimuAna);
    const bool count_only_good_events = true;
	se->run(nevent, count_only_good_events);
	PHGeomUtility::ExportGeomtry(se->topNode(),"geom.root");

	// finish job - close and save output files
	se->End();
	se->PrintTimer();
	//rc->WriteToFile("recoConsts.tsv");
	std::cout << "All done" << std::endl;
	// cleanup - delete the server and exit
	delete se;
	gSystem->Exit(0);
	return 0;
}
