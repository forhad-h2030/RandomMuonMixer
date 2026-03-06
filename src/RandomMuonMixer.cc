#include "RandomMuonMixer.h"
#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHObject.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <g4main/PHG4InEvent.h>
#include <g4main/PHG4Particlev2.h>
#include <interface_main/SQEvent_v1.h>
#include <interface_main/SQMCEvent_v1.h>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <HepMC/GenEvent.h>
#include <HepMC/GenParticle.h>
#include <HepMC/GenVertex.h>
#pragma GCC diagnostic pop

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>

RandomMuonMixer::RandomMuonMixer(const std::string& name)
  : SubsysReco(name)
{ m_rng.seed(0xBEEF1234ULL); }

int RandomMuonMixer::Init(PHCompositeNode* /*top*/) { return 0; }

int RandomMuonMixer::InitRun(PHCompositeNode* topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode* dstNode =
    dynamic_cast<PHCompositeNode*>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode) {
    std::cout << PHWHERE << " DST node missing — ABORTRUN" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_ineve = findNode::getClass<PHG4InEvent>(topNode, "PHG4INEVENT");
  if (!m_ineve) {
    m_ineve = new PHG4InEvent();
    dstNode->addNode(new PHIODataNode<PHObject>(m_ineve, "PHG4INEVENT", "PHObject"));
  }

  m_evt = findNode::getClass<SQEvent>(topNode, "SQEvent");
  if (!m_evt) {
    m_evt = new SQEvent_v1();
    dstNode->addNode(new PHIODataNode<PHObject>(m_evt, "SQEvent", "PHObject"));
  }

  m_mcevt = findNode::getClass<SQMCEvent>(topNode, "SQMCEvent");
  if (!m_mcevt) {
    m_mcevt = new SQMCEvent_v1();
    dstNode->addNode(new PHIODataNode<PHObject>(m_mcevt, "SQMCEvent", "PHObject"));
  }

  const char* mode_str[] = {
    "ANY_DIFFERENT_CHANNEL","DY_JPSI","DY_HADRON",
    "JPSI_HADRON","ANY_DIFFERENT_EVENT"
  };
  std::cout << "\n[RandomMuonMixer] ===== CONFIGURATION =====" << std::endl;
  std::cout << "[RandomMuonMixer]  mode         = "
            << mode_str[static_cast<int>(m_mode)] << std::endl;
  std::cout << "[RandomMuonMixer]  input emb_id = " << m_in_id << std::endl;
  std::cout << "[RandomMuonMixer]  pz range     = ["
            << m_pz_lo << ", " << m_pz_hi << "] GeV" << std::endl;
  std::cout << "[RandomMuonMixer]  pool_max     = " << m_pool_max << std::endl;
  std::cout << "[RandomMuonMixer]  warmup       = " << m_warmup_events << " events" << std::endl;
  std::cout << "[RandomMuonMixer]  mix/event    = " << m_mix_per_event << std::endl;
  std::cout << "[RandomMuonMixer]  target       = "
            << (m_target_mixed ? std::to_string(m_target_mixed) : "unlimited") << std::endl;
  std::cout << "[RandomMuonMixer]  vtx z        = ["
            << m_vz_lo << ", " << m_vz_hi << "] cm" << std::endl;
  std::cout << "[RandomMuonMixer]  output       -> PHG4InEvent (direct G4 injection)" << std::endl;
  std::cout << "[RandomMuonMixer]  pool         = unified pos+neg (channel info kept for track_id)" << std::endl;
  std::cout << "[RandomMuonMixer]  min mass     = " << m_min_mass   << " GeV" << std::endl;
  std::cout << "[RandomMuonMixer]  min pz sum   = " << m_min_pz_sum << " GeV (pz_pos + pz_neg)" << std::endl;
  std::cout << "[RandomMuonMixer]  bend mu+     = (" << m_bend_lo_pos << ", " << m_bend_hi_pos << ") px/pz rad" << std::endl;
  std::cout << "[RandomMuonMixer]  bend mu-     = (" << m_bend_lo_neg << ", " << m_bend_hi_neg << ") px/pz rad" << std::endl;
  std::cout << "[RandomMuonMixer]  vtx z range  = (" << m_vz_vtx_lo << ", " << m_vz_vtx_hi << ") cm" << std::endl;
  if (m_mode == Mode::ANY_DIFFERENT_EVENT) {
    std::cout << "[RandomMuonMixer]  NOTE: ANY_DIFFERENT_EVENT mode — ancestry classification" << std::endl;
    std::cout << "[RandomMuonMixer]        is SKIPPED. All muons pooled together." << std::endl;
    std::cout << "[RandomMuonMixer]        Any mu+ from event N paired with any mu- from event M (N≠M)." << std::endl;
  }
  std::cout << "[RandomMuonMixer] ==============================\n" << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

int RandomMuonMixer::End(PHCompositeNode* /*top*/)
{
  std::cout << "\n[RandomMuonMixer] ===== FINAL STATISTICS =====" << std::endl;
  std::cout << "[RandomMuonMixer]  Pythia events seen : " << m_events_seen << std::endl;
  std::cout << "[RandomMuonMixer]  Mixed pairs output : " << m_mixed_count << std::endl;
  std::cout << "[RandomMuonMixer]  Aborted / warmup   : " << m_aborted << std::endl;

  if (m_prefill_mode) {
    std::cout << "[RandomMuonMixer]  === PRE-FILL SUMMARY ===" << std::endl;
    std::cout << "[RandomMuonMixer]  mu+ pool size : " << m_pos_pool.size() << std::endl;
    std::cout << "[RandomMuonMixer]  mu- pool size : " << m_neg_pool.size() << std::endl;
    std::cout << "[RandomMuonMixer]  total pairs queued : " << m_total_pairs_made << std::endl;
    unsigned pp_jpsi=0,pp_dy=0,pp_had=0,np_jpsi=0,np_dy=0,np_had=0;
    for (const auto& c : m_pos_pool) { if(c.ch==1)++pp_jpsi; else if(c.ch==0)++pp_dy; else ++pp_had; }
    for (const auto& c : m_neg_pool) { if(c.ch==1)++np_jpsi; else if(c.ch==0)++np_dy; else ++np_had; }
    std::cout << "[RandomMuonMixer]  mu+ sources: jpsi=" << pp_jpsi << " dy=" << pp_dy << " had=" << pp_had << std::endl;
    std::cout << "[RandomMuonMixer]  mu- sources: jpsi=" << np_jpsi << " dy=" << np_dy << " had=" << np_had << std::endl;
  }
  if (m_events_seen > m_warmup_events) {
    unsigned post = m_events_seen - m_warmup_events;
    std::cout << "[RandomMuonMixer]  Mix efficiency     : "
              << (100.0*m_mixed_count/post) << " % (post-warmup)" << std::endl;
  }
  print_pools("leftover");
  std::cout << "[RandomMuonMixer] ==============================\n" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}


double RandomMuonMixer::uniform(double a, double b) const
{ std::uniform_real_distribution<double> d(a,b); return d(m_rng); }

double RandomMuonMixer::gauss(double m, double s) const
{ if(s<=0.) return m; std::normal_distribution<double> d(m,s); return d(m_rng); }

void RandomMuonMixer::print_pools(const std::string& tag) const {
  // Count how many of each channel are in the pool (for diagnostics)
  unsigned pos_jpsi=0, pos_dy=0, pos_had=0;
  unsigned neg_jpsi=0, neg_dy=0, neg_had=0;
  for (const auto& c : m_pos_pool) {
    if (c.ch==1) ++pos_jpsi; else if (c.ch==0) ++pos_dy; else ++pos_had;
  }
  for (const auto& c : m_neg_pool) {
    if (c.ch==1) ++neg_jpsi; else if (c.ch==0) ++neg_dy; else ++neg_had;
  }
  std::cout << "[RandomMuonMixer]  pools(" << tag << "):"
            << "  pos=" << m_pos_pool.size()
            << "(jpsi=" << pos_jpsi << " dy=" << pos_dy << " had=" << pos_had << ")"
            << "  neg=" << m_neg_pool.size()
            << "(jpsi=" << neg_jpsi << " dy=" << neg_dy << " had=" << neg_had << ")"
            << std::endl;
}
// HepMC access
const HepMC::GenEvent*
RandomMuonMixer::get_hepmc_event(PHCompositeNode* topNode) const
{
  auto* mp = findNode::getClass<PHHepMCGenEventMap>(topNode, "PHHepMCGenEventMap");
  if (!mp) {
    std::cout << PHWHERE << " Missing PHHepMCGenEventMap\n";
    return nullptr;
  }
  PHHepMCGenEvent* phe = mp->get(m_in_id);
  if (!phe) return nullptr;
  return phe->getEvent();
}

// Ancestry classification
void RandomMuonMixer::dump_ancestry(const HepMC::GenParticle* p, int depth) const
{
  if (!p || depth > 15) return;
  const HepMC::GenVertex* v = p->production_vertex();
  if (!v) return;
  for (auto it = v->particles_in_const_begin(); it != v->particles_in_const_end(); ++it) {
    const HepMC::GenParticle* par = *it;
    if (!par || par == p) continue;
    std::cout << std::string(depth*2,' ')
              << "pdg=" << par->pdg_id()
              << " status=" << par->status() << "\n";
    dump_ancestry(par, depth+1);
  }
}

bool RandomMuonMixer::has_ancestor_pdg(const HepMC::GenParticle* p,
                                        bool check_charmonium, bool check_dy,
                                        int depth) const
{
  if (!p || depth > 15) return false;
  const HepMC::GenVertex* v = p->production_vertex();
  if (!v) return false;
  for (auto it = v->particles_in_const_begin(); it != v->particles_in_const_end(); ++it) {
    const HepMC::GenParticle* par = *it;
    if (!par || par == p) continue;
    const int apdg = std::abs(par->pdg_id());
    if (check_charmonium &&
        (apdg==443||apdg==100443||apdg==441||apdg==10441||apdg==20443||apdg==445))
      return true;
    if (check_dy && (apdg==22||apdg==23||apdg==990))
      return true;
    if (has_ancestor_pdg(par, check_charmonium, check_dy, depth+1)) return true;
  }
  return false;
}

RandomMuonMixer::Channel
RandomMuonMixer::classify_muon(const HepMC::GenParticle* mu) const
{
  const bool is_jpsi = has_ancestor_pdg(mu, true,  false);
  const bool is_dy   = has_ancestor_pdg(mu, false, true);
  // Debug: print ancestry for first 5 muons to diagnose classification
  if (m_events_seen <= 5) {
    std::cout << "[RMM-classify] pid=" << mu->pdg_id()
              << " pz=" << mu->momentum().pz()
              << " -> " << (is_jpsi?"JPSI": is_dy?"DY":"HADRON") << std::endl;
    // Walk one level up to show immediate parent
    const HepMC::GenVertex* v = mu->production_vertex();
    if (v) {
      for (auto it = v->particles_in_const_begin(); it != v->particles_in_const_end(); ++it)
        std::cout << "[RMM-classify]   parent pdg=" << (*it)->pdg_id()
                  << " status=" << (*it)->status() << std::endl;
    }
  }
  if (is_jpsi) return Channel::JPSI;
  if (is_dy)   return Channel::DY;
  return Channel::HADRON;
}

void RandomMuonMixer::buffer_muons(const HepMC::GenEvent* evt, unsigned evid,
                                    double coll_vx, double coll_vy, double coll_vz, double coll_vt)
{
  if (!evt) return;
  const bool do_dump = m_ancestry_dump && (m_events_seen <= m_ancestry_dump_nevt);

  for (auto it = evt->particles_begin(); it != evt->particles_end(); ++it) {
    const HepMC::GenParticle* gp = *it;
    if (!gp || gp->status() != 1) continue;
    const int pid = gp->pdg_id();
    if (pid != 13 && pid != -13) continue;
    const double pz = gp->momentum().pz();
    if (pz < m_pz_lo || pz > m_pz_hi) continue;

    // Bending angle cut: px/pz must be in the spectrometer acceptance window.
    // The magnet bends in x, so px/pz reflects the track's bend angle.
    // mu+ (pid=-13): px/pz in (-0.15,  0.05)
    // mu- (pid= 13): px/pz in (-0.05,  0.15)
    const double bend = gp->momentum().px() / pz;
    if (pid == -13) {  // mu+
      if (bend < m_bend_lo_pos || bend > m_bend_hi_pos) continue;
    } else {           // mu-
      if (bend < m_bend_lo_neg || bend > m_bend_hi_neg) continue;
    }

    const Channel ch = classify_muon(gp);


    if (do_dump) {
      std::cout << "[RMM-Dump] evt=" << evid << "  pid=" << pid
                << "  pz=" << pz << "  -> " << ch_name(static_cast<int>(ch)) << "\n";
      dump_ancestry(gp, 1);
    }

    RMMuonCand c;
    c.pid      = pid;
    c.ch       = static_cast<int>(ch);
    c.event_id = evid;
    c.px = gp->momentum().px();
    c.py = gp->momentum().py();
    c.pz = pz;
    c.e  = gp->momentum().e();

    c.vx = coll_vx;
    c.vy = coll_vy;
    c.vz = coll_vz;
    c.vt = coll_vt;

    // Decay vertex: where the pi/K decayed to produce this muon (mm → cm).
    // Can be far downstream. Useful for target/gap/dump classification.
    {
      const HepMC::GenVertex* dv = gp->production_vertex();
      if (dv) {
        c.dvx = dv->position().x() * 0.1;
        c.dvy = dv->position().y() * 0.1;
        c.dvz = dv->position().z() * 0.1;
      }
    }

    {
      const double z_check = (c.dvz != 0.0) ? c.dvz : c.vz;
      if (z_check < m_vz_vtx_lo || z_check > m_vz_vtx_hi) continue;
    }

    if (pid == -13) m_pos_pool.push_back(c);
    else            m_neg_pool.push_back(c);
  }

  auto trim_pool = [this, evid](std::deque<RMMuonCand>& q) {
    unsigned count = 0;
    for (auto it = q.end(); it != q.begin(); ) {
      --it;
      if (it->event_id == evid && ++count > m_max_per_event)
        it = q.erase(it);
    }
    while (q.size() > m_pool_max) q.pop_front();
  };
  trim_pool(m_pos_pool);
  trim_pool(m_neg_pool);
}

bool RandomMuonMixer::make_one_mixed_pair(RMMixedPair& out)
{
  std::vector<const RMMuonCand*> pos_cands, neg_cands;
  pos_cands.reserve(m_pos_pool.size());
  neg_cands.reserve(m_neg_pool.size());
  for (const auto& c : m_pos_pool) pos_cands.push_back(&c);
  for (const auto& c : m_neg_pool) neg_cands.push_back(&c);

  if (pos_cands.empty() || neg_cands.empty()) return false;

  std::shuffle(pos_cands.begin(), pos_cands.end(), m_rng);
  std::shuffle(neg_cands.begin(), neg_cands.end(), m_rng);

  for (const auto* pp : pos_cands) {
    for (const auto* np : neg_cands) {
      if (np->event_id == pp->event_id) continue;
      if (pp->pz + np->pz < m_min_pz_sum) continue;
      double sum_e  = pp->e  + np->e;
      double sum_px = pp->px + np->px;
      double sum_py = pp->py + np->py;
      double sum_pz = pp->pz + np->pz;
      double mass2  = sum_e*sum_e - sum_px*sum_px - sum_py*sum_py - sum_pz*sum_pz;
      if (mass2 < m_min_mass * m_min_mass) continue;

      out.pos = *pp;
      out.neg = *np;

      // Interaction vertices (collision point) — used for G4 injection
      out.vx1 = pp->vx;  out.vy1 = pp->vy;
      out.vz1 = pp->vz;  out.vt1 = pp->vt;
      out.vx2 = np->vx;  out.vy2 = np->vy;
      out.vz2 = np->vz;  out.vt2 = np->vt;
      // Decay vertices (pi/K decay point) — stored for analysis
      out.dvx1 = pp->dvx; out.dvy1 = pp->dvy; out.dvz1 = pp->dvz;
      out.dvx2 = np->dvx; out.dvy2 = np->dvy; out.dvz2 = np->dvz;
      return true;
    }
  }
  return false;
}

// write_to_g4inevent
bool RandomMuonMixer::write_to_g4inevent(PHCompositeNode* topNode,
                                          const RMMixedPair& pair)
{
  if (!m_ineve) {
    m_ineve = findNode::getClass<PHG4InEvent>(topNode, "PHG4INEVENT");
    if (!m_ineve) {
      std::cout << PHWHERE << " PHG4INEVENT missing!" << std::endl;
      return false;
    }
  }
  m_ineve->Reset();
  int trackid_pos = (1 << 20)                     // mixed-origin flag
                  | (0 << 19)                     // 0 = mu+
                  | ((pair.pos.ch & 0x7) << 16)   // channel
                  | (pair.pos.event_id & 0xFFFF); // source event

  int vtx1 = m_ineve->AddVtx(pair.vx1, pair.vy1, pair.vz1, pair.vt1);
  {
    PHG4Particlev2* p = new PHG4Particlev2();
    p->set_track_id(trackid_pos);
    p->set_vtx_id(vtx1);
    p->set_parent_id(0);
    p->set_name("mu+");
    p->set_pid(-13);
    p->set_px(pair.pos.px);
    p->set_py(pair.pos.py);
    p->set_pz(pair.pos.pz);
    p->set_e(pair.pos.e);
    m_ineve->AddParticle(vtx1, p);
    if (m_embed_flag != 0) m_ineve->AddEmbeddedParticle(p, m_embed_flag);
  }

  // ---- mu- ----
  int trackid_neg = (1 << 20)                     // mixed-origin flag
                  | (1 << 19)                     // 1 = mu-
                  | ((pair.neg.ch & 0x7) << 16)   // channel
                  | (pair.neg.event_id & 0xFFFF); // source event

  int vtx2 = m_ineve->AddVtx(pair.vx2, pair.vy2, pair.vz2, pair.vt2);
  {
    PHG4Particlev2* p = new PHG4Particlev2();
    p->set_track_id(trackid_neg);
    p->set_vtx_id(vtx2);
    p->set_parent_id(0);
    p->set_name("mu-");
    p->set_pid(13);
    p->set_px(pair.neg.px);
    p->set_py(pair.neg.py);
    p->set_pz(pair.neg.pz);
    p->set_e(pair.neg.e);
    m_ineve->AddParticle(vtx2, p);
    if (m_embed_flag != 0) m_ineve->AddEmbeddedParticle(p, m_embed_flag);
  }

  ++m_eventcount;
  if (m_evt) {
    m_evt->set_run_id(0);
    m_evt->set_event_id(m_eventcount);  // total outputs so far
    m_evt->set_spill_id(pair.pos.event_id);
    m_evt->set_qie_rf_id(pair.neg.event_id);
  }
  if (m_mcevt) {
    m_mcevt->set_cross_section(0.0);
    int proc = (1 << 20)
             | ((pair.pos.ch & 0x7) << 16)
             | (pair.pos.event_id & 0xFFFF);
    m_mcevt->set_process_id(proc);
    m_mcevt->set_weight(static_cast<double>(pair.neg.ch));
  }

  return true;
}

int RandomMuonMixer::process_event(PHCompositeNode* topNode)
{
  // If prefill is done and queue is empty, the job is complete.
  if (m_prefill_mode && m_prefill_done && m_pair_queue.empty()) {
    std::cout << "[RandomMuonMixer] All " << m_total_pairs_made
              << " prefill pairs processed. Ending run." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (!m_pair_queue.empty()) {
    const RMMixedPair& pair = m_pair_queue.front();
    if (!write_to_g4inevent(topNode, pair)) {
      m_pair_queue.pop_front();
      ++m_aborted;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    ++m_mixed_count;
    if (m_debug && (m_mixed_count % m_debug_every == 0)) {
      std::cout << "[RandomMuonMixer] OUT #" << m_mixed_count
                << " (queue, " << m_pair_queue.size()-1 << " more)"
                << "  pool(+" << m_pos_pool.size() << "/-" << m_neg_pool.size() << ")"
                << "  mu+(" << ch_name(pair.pos.ch) << ",ev=" << pair.pos.event_id
                << ") pz=" << pair.pos.pz
                << "  mu-(" << ch_name(pair.neg.ch) << ",ev=" << pair.neg.event_id
                << ") pz=" << pair.neg.pz
                << "  vz1=" << pair.vz1 << " vz2=" << pair.vz2
                << "  dvz1=" << pair.dvz1 << " dvz2=" << pair.dvz2 << std::endl;
    }
    m_pair_queue.pop_front();
    if (m_target_mixed > 0 && m_mixed_count >= m_target_mixed) {
      std::cout << "[RandomMuonMixer] Target " << m_target_mixed << " reached.\n";
      m_pair_queue.clear();
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }

  // ---- Read new Pythia8 event ----
  ++m_events_seen;
  auto* mp = findNode::getClass<PHHepMCGenEventMap>(topNode, "PHHepMCGenEventMap");
  PHHepMCGenEvent* phe = mp ? mp->get(m_in_id) : nullptr;
  const HepMC::GenEvent* evt = phe ? phe->getEvent() : nullptr;
  if (!evt) {
    ++m_aborted;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // Extract the primary interaction vertex.
  // PHHepMCGenEvent::get_collision_vertex() is set by legacyVtxGen when
  double coll_vx = 0., coll_vy = 0., coll_vz = -300., coll_vt = 0.;
  {
    const auto& cv = phe->get_collision_vertex();
    if (cv.z() != 0.0) {
      coll_vx = cv.x();  // already in cm
      coll_vy = cv.y();
      coll_vz = cv.z();
    } else {
      // Method 2: beam particle (status=4) end_vertex in HepMC
      const HepMC::GenEvent* evt_tmp = phe->getEvent();
      if (evt_tmp) {
        for (auto ip = evt_tmp->particles_begin(); ip != evt_tmp->particles_end(); ++ip) {
          const HepMC::GenParticle* bp = *ip;
          if (bp->status() != 4 && bp->status() != 3) continue;
          const HepMC::GenVertex* ev = bp->end_vertex();
          if (!ev) continue;
          // HepMC positions in mm → cm
          double z = ev->position().z() * 0.1;
          if (z == 0.0) continue;  // skip unset vertices
          coll_vx = ev->position().x() * 0.1;
          coll_vy = ev->position().y() * 0.1;
          coll_vz = z;
          coll_vt = ev->position().t() * 0.1;
          break;
        }
      }
    }
  }
  if (m_events_seen <= 3)
    std::cout << "[RandomMuonMixer] collision vtx: ("
              << coll_vx << ", " << coll_vy << ", " << coll_vz << ")" << std::endl;

  buffer_muons(evt, m_events_seen, coll_vx, coll_vy, coll_vz, coll_vt);

  // ---- Pre-fill mode: accumulate pool until target reached, then mix ----
  if (m_prefill_mode && !m_prefill_done) {
    if (m_pos_pool.size() >= m_prefill_target && m_neg_pool.size() >= m_prefill_target) {
      m_prefill_done = true;
      std::cout << "\n[RandomMuonMixer] ===== PRE-FILL COMPLETE =====" << std::endl;
      std::cout << "[RandomMuonMixer]  mu+ pool: " << m_pos_pool.size() << std::endl;
      std::cout << "[RandomMuonMixer]  mu- pool: " << m_neg_pool.size() << std::endl;
      unsigned long long valid = 0;
      for (const auto& p : m_pos_pool)
        for (const auto& n : m_neg_pool)
          if (p.event_id != n.event_id) ++valid;
      std::cout << "[RandomMuonMixer]  valid pairs available: " << valid << std::endl;
      std::cout << "[RandomMuonMixer]  starting exhaustive mixing..." << std::endl;
      // Pre-queue ALL valid pairs
      for (const auto& p : m_pos_pool) {
        for (const auto& n : m_neg_pool) {
          if (p.event_id == n.event_id) continue;
          RMMixedPair pair;
          // Apply pair-level cuts
          if (p.pz + n.pz < m_min_pz_sum) continue;
          double e1 = std::sqrt(p.px*p.px + p.py*p.py + p.pz*p.pz + 0.01119);
          double e2 = std::sqrt(n.px*n.px + n.py*n.py + n.pz*n.pz + 0.01119);
          double mass2 = 2*(e1*e2 - p.px*n.px - p.py*n.py - p.pz*n.pz);
          if (mass2 < m_min_mass * m_min_mass) continue;
          pair.pos  = p;  pair.neg  = n;
          pair.vx1  = p.vx; pair.vy1 = p.vy; pair.vz1 = p.vz; pair.vt1 = p.vt;
          pair.vx2  = n.vx; pair.vy2 = n.vy; pair.vz2 = n.vz; pair.vt2 = n.vt;
          pair.dvz1 = p.dvz; pair.dvz2 = n.dvz;
          m_pair_queue.push_back(pair);
          ++m_total_pairs_made;
        }
      }
      std::cout << "[RandomMuonMixer]  pairs passing cuts queued: " << m_pair_queue.size() << std::endl;
    } else {
      if (m_debug && m_events_seen % 1000 == 0)
        std::cout << "[RandomMuonMixer] PREFILL " << m_pos_pool.size()
                  << "/" << m_prefill_target << " mu+,  "
                  << m_neg_pool.size() << "/" << m_prefill_target << " mu-" << std::endl;
      ++m_aborted;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
  }

  // ---- Warm-up phase ----
  if (!m_prefill_mode && m_events_seen <= m_warmup_events) {
    if (m_debug && m_events_seen % 10 == 0) {
      std::cout << "[RandomMuonMixer] WARM-UP " << m_events_seen
                << "/" << m_warmup_events << "  ";
      print_pools("pool");
    }
    ++m_aborted;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // ---- Mixing phase: generate m_mix_per_event pairs ----
  if (m_debug && m_events_seen == m_warmup_events+1) {
    std::cout << "[RandomMuonMixer] Warm-up complete, starting mixing.  ";
    print_pools("initial");
    // Warn if no DY or J/psi in pool — suggests config file is not loading correctly
    unsigned pos_jpsi=0, pos_dy=0, neg_jpsi=0, neg_dy=0;
    for (const auto& c : m_pos_pool) { if (c.ch==1) ++pos_jpsi; else if (c.ch==0) ++pos_dy; }
    for (const auto& c : m_neg_pool) { if (c.ch==1) ++neg_jpsi; else if (c.ch==0) ++neg_dy; }
    if (pos_jpsi+pos_dy+neg_jpsi+neg_dy == 0)
      std::cout << "[RandomMuonMixer] WARNING: pool has ZERO DY/J/psi muons after warmup!\n"
                << "[RandomMuonMixer]   Check phpythia8_comb.cfg — DY/Charmonium may not be active.\n"
                << "[RandomMuonMixer]   Only 1 unique pair will be produced (pool starvation).\n";
  }

  unsigned n_made = 0;
  for (unsigned i = 0; i < m_mix_per_event; ++i) {
    if (m_target_mixed > 0 &&
        (m_mixed_count + (unsigned)m_pair_queue.size()) >= m_target_mixed)
      break;

    RMMixedPair pair;
    if (!make_one_mixed_pair(pair)) break;

    m_pair_queue.push_back(pair);
    ++n_made;
  }

  if (n_made == 0) {
    if (m_debug) {
      // Most common cause: pool dominated by one event_id (prolific hadron event
      // filled all 2000 slots with the same source event).
      // Fix: reduce SetMaxPerEvent() or increase SetPoolMax().
      std::cout << "[RandomMuonMixer] evt=" << m_events_seen
                << "  No valid pairs (pool saturated by single event_id?).  ";
      print_pools("pool");
    }
    ++m_aborted;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // Output first pair now; rest stay in queue
  const RMMixedPair& first = m_pair_queue.front();
  if (!write_to_g4inevent(topNode, first)) {
    m_pair_queue.clear();
    ++m_aborted;
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  ++m_mixed_count;
  if (m_debug && (m_mixed_count % m_debug_every == 0)) {
    std::cout << "[RandomMuonMixer] OUT #" << m_mixed_count
              << " (+" << (m_pair_queue.size()-1) << " queued)"
              << "  mu+(" << ch_name(first.pos.ch) << ",ev=" << first.pos.event_id
              << ") pz=" << first.pos.pz
              << "  mu-(" << ch_name(first.neg.ch) << ",ev=" << first.neg.event_id
              << ") pz=" << first.neg.pz
              << "  vz1=" << first.vz1 << " vz2=" << first.vz2 << std::endl;
  }
  m_pair_queue.pop_front();

  if (m_target_mixed > 0 && m_mixed_count >= m_target_mixed) {
    std::cout << "[RandomMuonMixer] Target " << m_target_mixed << " reached.\n";
    m_pair_queue.clear();
  }

  return Fun4AllReturnCodes::EVENT_OK;
}
