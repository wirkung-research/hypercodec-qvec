/*
 * hypercodec_qvec.h — Public API for hypercodec-qvec
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#ifndef WIRKUNG_HYPERCODEC_QVEC_H
#define WIRKUNG_HYPERCODEC_QVEC_H

#include "hypercodec_qvec_abi.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Species S1: CAUSWT8_Golay24 (CAUSWT 24 B / CASEG2 64 B + 0-MUL Golay24 + SoftList64)
 * ============================================================================ */

typedef struct Golay24Table {
    Golay24IdxHeader hdr;
    uint32_t         h_rows12[12];
    uint32_t         cw24_4096[4096];
    uint32_t         syn_lut4096[4096];
} Golay24Table;

typedef struct Causwt8Bank {
    Caseg2Header     seg_hdr;
    CauswtV8Header   hdr;
    CauswtV8Atom    *atoms;
    Causwt24Desc    *descs;
    uint32_t         n_atoms;
    uint32_t         cap_atoms;
    Golay24Table     golay;
    uint32_t         csr_offsets[4097];
    uint32_t        *csr_atoms;
    uint32_t         csr_cap;
} Causwt8Bank;

typedef struct CauswtExecStats {
    uint32_t fired;
    int32_t  top_score;
    int32_t  top_domain;
    int32_t  top_view_class;
    uint32_t buckets_scanned;
    uint32_t atoms_evaluated;
    uint32_t decoded_bucket;
    int32_t  decoded_err_weight;
    uint64_t softlist_buckets[1];
} CauswtExecStats;

/* 0-MUL Extended Binary Golay [24,12,8] core */
void     hc_golay24_init_table(Golay24Table *tbl, const uint8_t proj_idx[24]);
uint32_t hc_golay24_encode_0mul(uint32_t msg12);
int32_t  hc_golay24_decode_hard_0mul(uint32_t r24, uint32_t *out_cw24, int32_t *out_weight);
uint32_t hc_golay24_decode_lut_0mul(uint32_t r24, const Golay24Table *tbl, int32_t *out_weight);
uint32_t hc_golay24_audit_all_w3(uint32_t msg12);
uint32_t hc_golay24_softlist64(const int64_t uw[256], const Golay24Table *tbl,
                               const uint64_t occ_bits[64], uint32_t list_k,
                               uint16_t out_buckets[HC_SOFTLIST_MAX]);

/* CAUSWT8 / CASEG2 bank construction, serialization & O(1) routed execution */
int      hc_causwt8_bank_init(Causwt8Bank *bank, uint32_t cap_atoms, int32_t foss_gate_q12,
                              int32_t top_k_atoms, const uint8_t proj_idx[24]);
void     hc_causwt8_bank_free(Causwt8Bank *bank);
int      hc_causwt8_bank_add_atom(Causwt8Bank *bank, const CauswtV8Atom *atom,
                                  const Causwt24Desc *desc_opt);
int      hc_causwt8_bank_build_csr(Causwt8Bank *bank);
int      hc_causwt8_serialize_caseg2(const Causwt8Bank *bank, uint8_t *out_buf,
                                     size_t out_cap, size_t *out_len);
int      hc_causwt8_verify_caseg2(const uint8_t *buf, size_t len, Caseg2Header *out_hdr);
int      hc_causwt8_exec_routed(const Causwt8Bank *bank, const int32_t q_fast_slow_q12[256],
                                const int32_t q_topic_q12[256], uint32_t list_k,
                                int32_t out_delta_q8[HC_VOCAB_SIZE], CauswtExecStats *out_stats);

/* ============================================================================
 * Species S2: WalshKerr64_Q40_24 (64-Mode Integer FWHT + Q40.24 Abelian Memory)
 * ============================================================================ */

typedef struct WalshKerr64State {
    int64_t  mem_q40_24[HC_KERR_MODES][HC_KERR_MODES];
    int64_t  mode_energy_q40_24[HC_KERR_MODES];
    int64_t  update_count;
    int64_t  bind_count;
    int64_t  unlearn_count;
    uint64_t state_seq;
    uint8_t  digest_sha256[32];
} WalshKerr64State;

void     hc_wk64_init(WalshKerr64State *st);
void     hc_wk64_dc_walsh_q12(const int32_t in_q12[64], int32_t out_wk_q12[64]);
int      hc_wk64_bind(WalshKerr64State *st, const int32_t key_q12[64],
                      const int32_t val_q12[64], int32_t sign);
int      hc_wk64_unlearn(WalshKerr64State *st, const int32_t key_q12[64],
                         const int32_t val_q12[64]);
int      hc_wk64_merge(WalshKerr64State *dst, const WalshKerr64State *a,
                       const WalshKerr64State *b);
int      hc_wk64_recall(const WalshKerr64State *st, const int32_t key_q12[64],
                        int32_t out_val_q12[64]);
void     hc_wk64_refresh_digest(WalshKerr64State *st);

/* ============================================================================
 * Species S3: MRAILv4_PRSM01 (Prefix-Riding Hash Chain + O(1) Anchor/Delta Replay)
 * ============================================================================ */

typedef struct Prsm01State {
    int64_t  lanes[HC_KERR_MODES];
    uint64_t step;
    uint32_t domain_id;
    uint32_t flags;
    uint8_t  state_sha256[32];
} Prsm01State;

typedef struct MrailV4Rail {
    MrailV4Header  hdr;
    Prsm01State   *anchors;
    uint32_t       n_anchors;
    uint32_t       cap_anchors;
    MrailV4Entry  *entries;
    uint32_t       cap_entries;
    Prsm01State    live_state;
} MrailV4Rail;

void     hc_mrail_ctx_hash(const char *tag, uint64_t seq, const uint8_t *payload,
                           size_t len, uint8_t out_tag16[16]);
int      hc_mrailv4_init(MrailV4Rail *rail, uint32_t anchor_stride,
                         uint32_t cap_entries, uint32_t domain_id);
void     hc_mrailv4_free(MrailV4Rail *rail);
int      hc_mrailv4_append_track(MrailV4Rail *rail, const char *ctx_label,
                                 const uint8_t *ctx_data, size_t ctx_len);
int      hc_mrailv4_append_delta(MrailV4Rail *rail, uint16_t n_deltas,
                                 const uint16_t *lane_idx, const int64_t *lane_delta);
int      hc_mrailv4_verify_chain(const MrailV4Rail *rail, uint32_t *out_bad_idx);
int      hc_mrailv4_replay_full(const MrailV4Rail *rail, uint32_t target_seq,
                                Prsm01State *out_state, uint32_t *out_steps);
int      hc_mrailv4_replay_o1(const MrailV4Rail *rail, uint32_t target_seq,
                              Prsm01State *out_state, uint32_t *out_steps);
int      hc_prsm01_serialize(const MrailV4Rail *rail, uint8_t *out_buf,
                             size_t cap, size_t *out_len);
int      hc_prsm01_deserialize(const uint8_t *buf, size_t len, MrailV4Rail *out_rail);

/* ============================================================================
 * Explicit C11 Transformation Morphisms (Phi_{1->2}, Phi_{2<->3}, Phi_{1->3})
 * ============================================================================ */

typedef struct HcMorph12Report {
    uint32_t atoms_routed;
    uint32_t golay_healed_w3;
    uint32_t softlist_hits;
    uint32_t abelian_diff_bytes;
    uint32_t forget_err_bytes;
    int64_t  recall_max_err_q12;
    uint64_t elapsed_ns;
} HcMorph12Report;

typedef struct HcMorph23Report {
    uint32_t steps_committed;
    uint32_t anchors_emitted;
    uint32_t o1_replay_steps;
    uint32_t full_replay_steps;
    uint32_t replay_diff_bytes;
    uint32_t tamper_rejected;
    uint32_t live_diff_bytes;
    uint32_t prsm01_bytes;
    uint64_t elapsed_ns;
} HcMorph23Report;

typedef struct HcMorph13Report {
    uint32_t queries_processed;
    uint32_t golay_mismatches;
    uint32_t abelian_diff_bytes;
    uint32_t forget_err_bytes;
    uint32_t replay_diff_bytes;
    uint32_t tamper_rejected;
    uint32_t prsm01_bytes;
    uint64_t elapsed_ns;
} HcMorph13Report;

int hc_morph_s1_to_s2(const Causwt8Bank *bank, uint32_t n_atoms, HcMorph12Report *rep);
int hc_morph_s2_to_s3(uint32_t n_steps, uint32_t anchor_stride, uint32_t target_seq,
                      HcMorph23Report *rep);
int hc_morph_s1_to_s3(const Causwt8Bank *bank, uint32_t n_queries, uint32_t anchor_stride,
                      HcMorph13Report *rep);

#ifdef __cplusplus
}
#endif

#endif /* WIRKUNG_HYPERCODEC_QVEC_H */
