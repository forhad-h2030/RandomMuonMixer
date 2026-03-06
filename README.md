# RandomMuonMixer

A Fun4All subsystem for generating combinatorial muon background events in SpinQuest (E1039). It reads Pythia8-generated muons, buffers them across many scatters, and pairs tracks from **different** Pythia events to simulate the uncorrelated dimuon background seen in real data.

---

## How the Mixing Works

### Phase 1 — Warm-Up
The mixer accumulates a pool by processing the first `N` Pythia8 events without producing output (`ABORTEVENT`), ensuring the pool spans many distinct scatters before pairing begins. Default: 50 events.

### Phase 2 — Mixing
For each new Pythia event after warm-up, the mixer buffers new muons, generates `M` mixed pairs from the pool (candidates are **not consumed** — the same muon can contribute to many pairs), pushes all `M` pairs into an internal queue, and Fun4All drains the queue one pair per `process_event()` call. This gives `M` G4 output events per 1 Pythia input event.

### The Pairing Rule
The only hard constraint: **mu+ and mu- must come from different Pythia8 scatters** (`event_id` must differ). 
### Per-Track Acceptance Cuts (applied at pool fill time)
Before a muon enters the pool it must pass:

| Cut | mu+ (`pid=-13`) | mu- (`pid=13`) |
|-----|----------------|----------------|
| pz range | `[m_pz_lo, m_pz_hi]` | same |
| bend `px/pz` | `[−0.15, +0.05]` | `[−0.05, +0.15]` |
| vertex z (dvz or vz) | `[m_vz_vtx_lo, m_vz_vtx_hi]` | same |

### Per-Pair Cuts (applied during mixing)
After a candidate pair is formed it must pass:

| Cut | Value | Purpose |
|-----|-------|---------|
| `pz(mu+) + pz(mu-)` | `> 50 GeV` | reject very soft pairs |
| invariant mass | `> 1.0 GeV` | remove low-mass combinatorial |

## Pool Diversity Guard (`SetMaxPerEvent`)
Soft QCD scatters can produce many π/K → μ decays per event. Without a cap, one prolific event floods the pool with a single `event_id`, making cross-event pairing impossible. `SetMaxPerEvent(N)` limits how many candidates from any single Pythia event enter the pool (per sign). The first `N` candidates that pass the per-track cuts (pz, bend, vtx z) are kept in HepMC particle order; the rest are discarded — no random selection is applied since the goal is purely pool diversity, not optimal track selection.

```
Without guard:  pool = [ev=1042 × 2000]  → all pairs are same-event → rejected
With guard:     pool = [ev=1000×10, ev=1001×10, ..., ev=1199×10]
                     → 200 distinct events → pairing always possible
```
---

## Event Flow

```
Fun4Sim(100) called
│
├── Pythia event #1–50  ──► buffer muons ──► ABORTEVENT  (warm-up)
│
├── Pythia event #51    ──► buffer muons
│                           generate 10 pairs ──► queue
│                           pop pair #1 ──► PHG4InEvent ──► G4+reco ──► accepted ✓
├── process_event() #52 ──► pop pair #2 from queue  (no Pythia read)
│   ...
├── process_event() #61 ──► queue empty ──► read Pythia event #52 ...
│
└── Fun4All stops when accepted_count == 100
```

At ~5% acceptance, 100 accepted pairs require ~2000 mixer outputs = ~200 Pythia events + 50 warm-up = ~250 Pythia throws total.

---

## Track ID Encoding

Every `PHG4Particle` carries an encoded `track_id` that survives into the truth track vector (`gTrackID`):

```
Bit 20    : 1 = produced by RandomMuonMixer
Bit 19    : 0 = mu+,  1 = mu-
Bits 16-18: channel  (0=DY, 1=J/ψ, 2=hadron)
Bits  0-15: source Pythia8 event_id
```

Use the `RMMTrackID` helper to decode in analysis:
```cpp
int tid = gTrackID[i];
if (RMMTrackID::is_mixed(tid)) {
    int  src   = RMMTrackID::source_event(tid);    // which Pythia scatter
    int  ch    = RMMTrackID::channel(tid);          // 0=DY,1=JPSI,2=HADRON
    bool is_up = RMMTrackID::is_muplus(tid);
}
```
A valid mixed pair always has `source_event(pos_tid) != source_event(neg_tid)`.

---

### Setup and Compile

```bash
git clone https://github.com/forhad-h2030/RandomMuonMixer
source setup.sh
cmake-this
make-this
```

### Test Locally
```bash
cd work_reco
root -b 'Fun4Sim.C(5)'
```

### Large-Scale Production
For large event samples, submit to the grid. See the
[grid submission Wiki](https://github.com/E1039-Collaboration/e1039-wiki/wiki/Submit-jobs-to-the-grid)
and the
[E1039 simulation tutorial](https://github.com/E1039-Collaboration/e1039-wiki/wiki/E1039-simulation-tutorial---Apr.-19).
---

```cpp
RandomMuonMixer* mix = new RandomMuonMixer("mix");

mix->SetInputEmbeddingID(1);           // must match PHPythia8 embedding id
mix->SetMode(RandomMuonMixer::Mode::ANY_DIFFERENT_EVENT);

// Per-track acceptance
mix->SetPzRange(20., 120.);            // GeV
mix->SetBendRangePos(-0.15,  0.05);   // mu+ px/pz 
mix->SetBendRangeNeg(-0.05,  0.15);   // mu- px/pz 

// Per-pair cuts
mix->SetMinMass(1.0);                  // GeV
mix->SetMinPzSum(50.0);               // GeV 

// Pool diversity: max candidates from any single Pythia event (per sign)
// With pool_max=2000 and max_per_event=10, pool always spans ~200 distinct events
mix->SetPoolMax(2000);
mix->SetMaxPerEvent(10);

// Statistics multiplier: pairs generated per Pythia event
// Increase to 50-100 for higher output rate (pool diversity permitting)
mix->SetWarmUpEvents(50);
mix->SetMixingsPerEvent(10);
mix->SetTargetMixedCount(0);          // 0 = unlimited

mix->EnableDebug(true);
mix->SetDebugEvery(100);

se->registerSubsystem(mix);
```
