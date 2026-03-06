#ifndef RANDOMMUONMIXER_H__
#define RANDOMMUONMIXER_H__

// ============================================================================
// RandomMuonMixer — combinatorial muon background generator for SpinQuest
// Architecture:
//   - Reads muon tracks from PHHepMCGenEventMap (Pythia8 output)
//   - Buffers them into per-channel pools across many events
//   - Pairs mu+ and mu- from DIFFERENT Pythia8 scatters
//   - Writes the mixed pair directly to PHG4InEvent (same as real generators)
//   - Downstream G4/reco chain sees it as a normal two-track event
// ============================================================================

#include <fun4all/SubsysReco.h>
#include <deque>
#include <random>
#include <string>
#include <vector>

class PHCompositeNode;
class PHG4InEvent;
class SQEvent;
class SQMCEvent;

namespace HepMC {
  class GenEvent;
  class GenParticle;
  class GenVertex;
}

// A buffered muon candidate from one Pythia8 scatter
struct RMMuonCand {
  int      ch       = 0;   // 0=DY, 1=JPSI, 2=HADRON
  int      pid      = 0;   // -13=mu+, 13=mu-
  unsigned event_id = 0;   
  double   px=0, py=0, pz=0, e=0;
  double   vx=0,  vy=0,  vz=0,  vt=0;
  double   dvx=0, dvy=0, dvz=0;
};

struct RMMixedPair {
  RMMuonCand pos, neg;
  double vx1=0, vy1=0, vz1=0, vt1=0;
  double vx2=0, vy2=0, vz2=0, vt2=0;
  // Decay vertices (where pi/K decayed) — stored for analysis/diagnostics
  double dvx1=0, dvy1=0, dvz1=0;
  double dvx2=0, dvy2=0, dvz2=0;
};

class RandomMuonMixer : public SubsysReco
{
public:
  enum class Channel : int { DY=0, JPSI=1, HADRON=2 };

  enum class Mode : int {
    ANY_DIFFERENT_CHANNEL = 0,  // different physics channel + different event
    DY_JPSI               = 1,
    DY_HADRON             = 2,
    JPSI_HADRON           = 3,
    ANY_DIFFERENT_EVENT   = 4   // pure combinatorial: just different Pythia8 scatter
  };



  explicit RandomMuonMixer(const std::string& name = "RandomMuonMixer");
  ~RandomMuonMixer() override = default;

  int Init         (PHCompositeNode*) override;
  int InitRun      (PHCompositeNode*) override;
  int process_event(PHCompositeNode*) override;
  int End          (PHCompositeNode*) override;

  void SetInputEmbeddingID(int id)      { m_in_id = id; }
  void SetMode(Mode m)                  { m_mode  = m;  }
  void SetPzRange(double lo, double hi) { m_pz_lo=lo; m_pz_hi=hi; }
  void SetPoolMax(size_t n)             { m_pool_max = n; }
  void SetPreFillMode(bool v=true)      { m_prefill_mode = v; }
  void SetPreFillTarget(unsigned n)     { m_prefill_target = n; m_pool_max = n + 100; }
  void SetMaxPerEvent(size_t n)         { m_max_per_event = n; }


  void SetSeed(uint64_t s)              { m_rng.seed(s); }
  void SetEmbedFlag(int flag)           { m_embed_flag = flag; }

  // Warm-up: accumulate this many Pythia events before mixing starts
  void SetWarmUpEvents(unsigned n)      { m_warmup_events = n; }
  void SetMixingsPerEvent(unsigned n)   { m_mix_per_event = n; }
  // Stop after this many total mixed pairs (0 = unlimited)
  void SetTargetMixedCount(unsigned n)  { m_target_mixed = n; }

  void SetMinMass(double m)   { m_min_mass    = m; }
  void SetMinPzSum(double v)  { m_min_pz_sum  = v; }

  // Bending angle (px/pz) acceptance window — applied per-track before pool fill.
  // Reflects spectrometer magnet acceptance; sign convention differs by charge.
  // mu+ (pid=-13): default (-0.15,  0.05)
  // mu- (pid= 13): default (-0.05,  0.15)
  void SetBendRangePos(double lo, double hi) { m_bend_lo_pos=lo; m_bend_hi_pos=hi; }
  void SetBendRangeNeg(double lo, double hi) { m_bend_lo_neg=lo; m_bend_hi_neg=hi; }

  // Decay vertex z range — muons from pi/K decaying outside this window are rejected.
  // Default: target face to end of gap (-302, 0) cm.
  void SetVtxZRange(double lo, double hi) { m_vz_vtx_lo=lo; m_vz_vtx_hi=hi; }
  void EnableDebug(bool v=true)          { m_debug = v; }
  void SetDebugEvery(unsigned n)         { m_debug_every = (n?n:1); }
  void EnableAncestryDump(bool v)        { m_ancestry_dump = v; }
  void SetAncestryDumpEvents(unsigned n) { m_ancestry_dump_nevt = n; }

private:
  const HepMC::GenEvent* get_hepmc_event(PHCompositeNode*) const;
  Channel classify_muon(const HepMC::GenParticle* mu) const;
  bool    has_ancestor_pdg(const HepMC::GenParticle* p,
                            bool check_charmonium, bool check_dy,
                            int depth=0) const;
  void    dump_ancestry(const HepMC::GenParticle* p, int depth=0) const;
  void buffer_muons(const HepMC::GenEvent* evt, unsigned evid,
                    double coll_vx, double coll_vy, double coll_vz, double coll_vt);
  bool make_one_mixed_pair(RMMixedPair& out);
  bool write_to_g4inevent(PHCompositeNode*, const RMMixedPair& pair);
  double uniform(double a, double b) const;
  double gauss  (double m, double s) const;

  std::string ch_name(int ch) const {
    if (ch==0) return "DY";
    if (ch==1) return "JPSI";
    if (ch==2) return "HADRON";
    return "UNK";
  }
  void print_pools(const std::string& tag) const;
  // Two pools only: positive (mu+) and negative (mu-)
  std::deque<RMMuonCand> m_pos_pool;   // all mu+
  std::deque<RMMuonCand> m_neg_pool;   // all mu-
  // Pre-generated pair queue — drained before reading new Pythia events
  std::deque<RMMixedPair> m_pair_queue;
  mutable std::mt19937_64 m_rng;

  int      m_in_id         = 1;
  int      m_embed_flag    = 1;
  Mode     m_mode          = Mode::ANY_DIFFERENT_EVENT;
  double   m_pz_lo         = -1e9,  m_pz_hi = +1e9;
  size_t   m_pool_max      = 2000;
  // Max candidates from any single Pythia event allowed in pool (per sign per channel).
  // Prevents one prolific event (many pi/K decays) from flooding the pool with
  // a single event_id, which makes cross-event pairing impossible.
  // Rule of thumb: pool_max / expected_distinct_events_in_pool (e.g. 2000/200 = 10)
  size_t   m_max_per_event = 10;
  unsigned m_warmup_events = 50;
  unsigned m_mix_per_event = 5;
  unsigned m_target_mixed  = 0;
  double m_min_mass    = 1.0;   // GeV — pairs below this are skipped
  double m_min_pz_sum  = 50.0; // GeV — pz(mu+) + pz(mu-) must exceed this
  double m_bend_lo_pos = -0.15, m_bend_hi_pos =  0.05;  // mu+
  double m_bend_lo_neg = -0.05, m_bend_hi_neg =  0.15;  // mu-
  double m_vz_vtx_lo = -310.0, m_vz_vtx_hi = 0.0;

  // Pre-fill mode
  bool         m_prefill_mode   = false;
  unsigned     m_prefill_target = 1000;
  bool         m_prefill_done   = false;
  unsigned long long m_total_pairs_made = 0;
  static constexpr double MUON_MASS = 0.10566;  // GeV/c^2

  // State
  unsigned m_events_seen = 0;
  unsigned m_mixed_count = 0;
  unsigned m_aborted     = 0;

  // Debug
  bool     m_debug              = false;
  unsigned m_debug_every        = 100;
  bool     m_ancestry_dump      = false;
  unsigned m_ancestry_dump_nevt = 10;

  // Cached node pointers (set in InitRun)
  PHG4InEvent* m_ineve  = nullptr;
  SQEvent*     m_evt    = nullptr;
  SQMCEvent*   m_mcevt  = nullptr;
  unsigned     m_eventcount = 0;
};
struct RMMTrackID {
  // Encode (called internally by RandomMuonMixer)
  static int encode(int source_event_id, int channel, bool is_muplus) {
    int sign_bit = is_muplus ? 0 : 1;
    return (sign_bit << 19) | ((channel & 0x7) << 16) | (source_event_id & 0xFFFF);
  }

  // Decode
  static int  source_event(int tid) { return  tid & 0xFFFF; }
  static int  channel     (int tid) { return (tid >> 16) & 0x7; }
  static bool is_muplus   (int tid) { return ((tid >> 19) & 0x1) == 0; }
  static bool is_muminus  (int tid) { return ((tid >> 19) & 0x1) == 1; }

  // Returns true if this track_id was set by RandomMuonMixer.
  // Convention: mixer always sets bit 20 = 1 as a "mixed" flag.
  static bool is_mixed    (int tid) { return ((tid >> 20) & 0x1) == 1; }

  static const char* channel_name(int tid) {
    switch (channel(tid)) {
      case 0: return "DY";
      case 1: return "JPSI";
      case 2: return "HADRON";
      default: return "UNK";
    }
  }
};

#endif
