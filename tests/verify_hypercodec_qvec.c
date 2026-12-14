/*
 * verify_hypercodec_qvec.c — Exhaustive Zero-FP Verification Suite for hypercodec-qvec
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "hypercodec_qvec.h"

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void build_synthetic_bank(Causwt8Bank *bank, uint32_t n_atoms) {
    uint8_t proj[24];
    for (uint32_t k = 0u; k < 24u; ++k) proj[k] = (uint8_t)(k * 10u + 3u);
    assert(hc_causwt8_bank_init(bank, n_atoms, 256, 4, proj) == HC_OK);

    uint64_t rng = 0xD1B54A32D192ED03ULL;
    for (uint32_t a = 0u; a < n_atoms; ++a) {
        CauswtV8Atom at;
        memset(&at, 0, sizeof(at));
        at.domain_id = (uint8_t)(a & 7u);
        at.view_class = (uint8_t)(a & 7u);
        at.g_scale_q12 = 4096;
        at.u_scale_q12 = 4096;
        at.sharp_q8 = 256;
        at.atom_hash = (uint32_t)(0xA5A50000u ^ (a * 2654435761u));

        /* Populate background u_bits_256 first, then write exact Golay codeword at proj[0..23] */
        for (int i = 0; i < 32; ++i) {
            if (i != 0 && (hc_splitmix64(rng++) & 1ULL)) {
                uint8_t idx = (uint8_t)(i * 8 + 1);
                at.u_bits_256[idx >> 3] |= (uint8_t)(1u << (idx & 7u));
            }
        }
        uint32_t bkt = (a * 37u + 13u) & 0xFFFu;
        uint32_t cw = hc_golay24_encode_0mul(bkt);
        for (int k = 0; k < 24; ++k) {
            uint8_t p = proj[k];
            if ((cw >> k) & 1u) {
                at.u_bits_256[p >> 3] |= (uint8_t)(1u << (p & 7u));
            } else {
                at.u_bits_256[p >> 3] &= (uint8_t)~(1u << (p & 7u));
            }
        }
        int8_t trits[256];
        for (int i = 0; i < 256; ++i) {
            uint64_t r = hc_splitmix64(rng + (uint64_t)i);
            trits[i] = (r % 3ULL == 0ULL) ? 1 : ((r % 3ULL == 1ULL) ? -1 : 0);
        }
        trits[255] = 1;
        hc_pack_trit256(trits, at.g_trit_256);
        for (int j = 0; j < 16; ++j) {
            at.tok_ids[j] = (uint16_t)((a * 13u + (uint32_t)j * 7u) % HC_VOCAB_SIZE);
            at.tok_lg_q8[j] = (int16_t)(128 + (j & 7) * 16);
        }
        assert(hc_causwt8_bank_add_atom(bank, &at, NULL) == HC_OK);
    }
    assert(hc_causwt8_bank_build_csr(bank) == HC_OK);
}

static void make_atom_query(const Causwt8Bank *bank, uint32_t atom_id,
                            uint32_t flip_mask24, int32_t weak_flip,
                            int32_t q_fs_q12[256], int32_t q_top_q12[256]) {
    const CauswtV8Atom *at = &bank->atoms[atom_id];
    int64_t uw[256], xw[256];
    int8_t trits[256];
    hc_unpack_trit256(at->g_trit_256, trits);
    for (int i = 0; i < 256; ++i) {
        uint32_t ubit = (at->u_bits_256[i >> 3] >> (i & 7u)) & 1u;
        uw[i] = ubit ? 256LL : -256LL;
        xw[i] = (int64_t)trits[i] * 256LL;
    }
    for (int k = 0; k < 24; ++k) {
        if ((flip_mask24 >> k) & 1u) {
            uint8_t idx = bank->golay.hdr.proj_idx[k];
            uw[idx] = weak_flip ? (-uw[idx] / 4) : (-uw[idx]);
        }
    }
    /* Invert FWHT256 (H^2 = 256 I => scale by >> 4 since forward exec shifts >> 4) */
    hc_fwht256_i64(uw);
    hc_fwht256_i64(xw);
    for (int i = 0; i < 256; ++i) {
        q_top_q12[i] = (int32_t)(uw[i] >> 4);
        q_fs_q12[i]  = (int32_t)(xw[i] >> 4);
    }
}

int main(void) {
    printf("=== hypercodec-qvec Zero-FP Verification Suite ===\n");

    /* 0. Exact C11 Struct Sizes */
    printf("[STRUCTS] Causwt24Desc=%zu B | Caseg2Header=%zu B | CauswtV8Header=%zu B | CauswtV8Atom=%zu B | Golay24IdxHeader=%zu B\n",
           sizeof(Causwt24Desc), sizeof(Caseg2Header), sizeof(CauswtV8Header),
           sizeof(CauswtV8Atom), sizeof(Golay24IdxHeader));
    printf("[STRUCTS] WalshKerr64State=%zu B | MrailV4Header=%zu B | MrailV4Entry=%zu B | Prsm01Header=%zu B | Prsm01State=%zu B\n",
           sizeof(WalshKerr64State), sizeof(MrailV4Header), sizeof(MrailV4Entry),
           sizeof(Prsm01Header), sizeof(Prsm01State));

    assert(sizeof(Causwt24Desc) == 24u);
    assert(sizeof(Caseg2Header) == 64u);
    assert(sizeof(CauswtV8Header) == 32u);
    assert(sizeof(CauswtV8Atom) == 160u);
    assert(sizeof(Golay24IdxHeader) == 40u);
    assert(sizeof(MrailV4Header) == 64u);
    assert(sizeof(MrailV4Entry) == 128u);
    assert(sizeof(Prsm01Header) == 64u);

    /* 1. Species S1: CAUSWT8_Golay24 */
    uint64_t t_s1_0 = hc_now_ns();
    uint32_t golay_w3_ok = hc_golay24_audit_all_w3(0xA5Au);
    assert(golay_w3_ok == 2325u);

    Causwt8Bank bank;
    const uint32_t N_ATOMS = 1024u;
    build_synthetic_bank(&bank, N_ATOMS);

    /* Exhaustive LUT vs Hard check on 2,325 patterns */
    uint32_t lut_w3_ok = 0u;
    uint32_t test_msg = 0x5C3u;
    uint32_t test_cw = hc_golay24_encode_0mul(test_msg);
    if (hc_golay24_decode_lut_0mul(test_cw, &bank.golay, NULL) == test_msg) lut_w3_ok++;
    for (int i = 0; i < 24; ++i) {
        if (hc_golay24_decode_lut_0mul(test_cw ^ (1u << i), &bank.golay, NULL) == test_msg) lut_w3_ok++;
        for (int j = i + 1; j < 24; ++j) {
            if (hc_golay24_decode_lut_0mul(test_cw ^ (1u << i) ^ (1u << j), &bank.golay, NULL) == test_msg) lut_w3_ok++;
            for (int k = j + 1; k < 24; ++k) {
                uint32_t e = (1u << i) | (1u << j) | (1u << k);
                if (hc_golay24_decode_lut_0mul(test_cw ^ e, &bank.golay, NULL) == test_msg) lut_w3_ok++;
            }
        }
    }
    assert(lut_w3_ok == 2325u);

    /* CASEG2 64B serialization + CRC32 + SHA256 + tamper rejection */
    size_t seg_cap = sizeof(Caseg2Header) + sizeof(CauswtV8Header) +
                     N_ATOMS * (sizeof(Causwt24Desc) + sizeof(CauswtV8Atom)) + 64u;
    uint8_t *seg_buf = (uint8_t *)malloc(seg_cap);
    size_t seg_len = 0u;
    assert(seg_buf && hc_causwt8_serialize_caseg2(&bank, seg_buf, seg_cap, &seg_len) == HC_OK);
    Caseg2Header ver_hdr;
    assert(hc_causwt8_verify_caseg2(seg_buf, seg_len, &ver_hdr) == HC_OK);
    seg_buf[seg_len - 17u] ^= 0x04u;
    uint32_t seg_tamper_rej = (hc_causwt8_verify_caseg2(seg_buf, seg_len, NULL) != HC_OK) ? 1u : 0u;
    assert(seg_tamper_rej == 1u);
    free(seg_buf);

    /* Routed Golay w<=3 hard + w=4 SoftList64 recovery */
    const uint32_t N_Q = 128u;
    uint32_t hard_hits = 0u, soft_hits = 0u;
    uint64_t eval_sum_hard = 0ULL, eval_sum_soft = 0ULL;
    int32_t q_fs[256], q_top[256], out_delta[HC_VOCAB_SIZE];
    for (uint32_t q = 0u; q < N_Q; ++q) {
        uint32_t aid = (q * 7u) % N_ATOMS;
        uint32_t expect_bkt = (bank.descs[aid].golay_cw24 >> 12) & 0xFFFu;
        uint32_t err3 = (1u << (q % 24u)) ^ (1u << ((q + 7u) % 24u)) ^ (1u << ((q + 15u) % 24u));
        make_atom_query(&bank, aid, err3, 0, q_fs, q_top);
        CauswtExecStats st;
        assert(hc_causwt8_exec_routed(&bank, q_fs, q_top, 1u, out_delta, &st) == HC_OK);
        eval_sum_hard += st.atoms_evaluated;
        if (st.decoded_bucket == expect_bkt && st.fired > 0u) hard_hits++;

        /* Weight-4 noise beyond t=3 hard bound resolved by SoftList64 */
        uint32_t err4 = err3 ^ (1u << ((q + 19u) % 24u));
        make_atom_query(&bank, aid, err4, 1, q_fs, q_top);
        assert(hc_causwt8_exec_routed(&bank, q_fs, q_top, 16u, out_delta, &st) == HC_OK);
        eval_sum_soft += st.atoms_evaluated;
        if (st.fired > 0u) soft_hits++;
    }
    uint64_t dt_s1 = hc_now_ns() - t_s1_0;
    assert(hard_hits == N_Q && soft_hits == N_Q);
    printf("[PASS S1] CAUSWT(24 B)/CASEG2(64 B) | atoms=%u seg_bytes=%zu seg_tamper_rej=%u | golay_w3=%u/2325 lut_w3=%u/2325 | hard_w3=%u/%u (avg_eval=%llu) softlist64_w4=%u/%u (avg_eval=%llu) | %llu ns\n",
           N_ATOMS, seg_len, seg_tamper_rej, golay_w3_ok, lut_w3_ok,
           hard_hits, N_Q, (unsigned long long)(eval_sum_hard / N_Q),
           soft_hits, N_Q, (unsigned long long)(eval_sum_soft / N_Q),
           (unsigned long long)dt_s1);

    /* 2. Species S2: WalshKerr64_Q40_24 */
    uint64_t t_s2_0 = hc_now_ns();
    const uint32_t N_REC = 256u;
    int32_t (*s2_k)[64] = (int32_t (*)[64])calloc(N_REC, sizeof(int32_t[64]));
    int32_t (*s2_v)[64] = (int32_t (*)[64])calloc(N_REC, sizeof(int32_t[64]));
    assert(s2_k && s2_v);
    for (uint32_t r = 0u; r < N_REC; ++r) {
        uint32_t row = (r % 63u) + 1u;
        for (int i = 0; i < 64; ++i) {
            uint32_t par = hc_popcnt32_0mul(row & (uint32_t)i) & 1u;
            s2_k[r][i] = par ? -HC_Q12_ONE : HC_Q12_ONE;
            s2_v[r][i] = (int32_t)((((r * 29u + (uint32_t)i * 11u) % 2048u)) - 1024);
        }
    }

    WalshKerr64State wk_fwd, wk_rev, wk_a, wk_b, wk_ab, wk_ba, wk_never;
    hc_wk64_init(&wk_fwd);
    hc_wk64_init(&wk_rev);
    hc_wk64_init(&wk_a);
    hc_wk64_init(&wk_b);
    hc_wk64_init(&wk_ab);
    hc_wk64_init(&wk_ba);
    hc_wk64_init(&wk_never);

    for (uint32_t r = 0u; r < N_REC; ++r) {
        assert(hc_wk64_bind(&wk_fwd, s2_k[r], s2_v[r], +1) == HC_OK);
        if (r < N_REC / 2u) assert(hc_wk64_bind(&wk_a, s2_k[r], s2_v[r], +1) == HC_OK);
        else assert(hc_wk64_bind(&wk_b, s2_k[r], s2_v[r], +1) == HC_OK);
        if (r >= 32u) assert(hc_wk64_bind(&wk_never, s2_k[r], s2_v[r], +1) == HC_OK);
    }
    for (uint32_t r = N_REC; r > 0u; --r) {
        assert(hc_wk64_bind(&wk_rev, s2_k[r - 1u], s2_v[r - 1u], +1) == HC_OK);
    }
    assert(hc_wk64_merge(&wk_ab, &wk_a, &wk_b) == HC_OK);
    assert(hc_wk64_merge(&wk_ba, &wk_b, &wk_a) == HC_OK);

    uint32_t abelian_diff = 0u;
    for (size_t b = 0u; b < sizeof(wk_fwd.mem_q40_24); ++b) {
        uint8_t x = ((const uint8_t *)wk_fwd.mem_q40_24)[b];
        if (x != ((const uint8_t *)wk_rev.mem_q40_24)[b] ||
            x != ((const uint8_t *)wk_ab.mem_q40_24)[b] ||
            x != ((const uint8_t *)wk_ba.mem_q40_24)[b]) {
            abelian_diff++;
        }
    }
    if (memcmp(wk_fwd.digest_sha256, wk_ab.digest_sha256, 32u) != 0 ||
        memcmp(wk_ab.digest_sha256, wk_ba.digest_sha256, 32u) != 0) {
        abelian_diff++;
    }

    for (uint32_t r = 0u; r < 32u; ++r) {
        assert(hc_wk64_unlearn(&wk_fwd, s2_k[r], s2_v[r]) == HC_OK);
    }
    uint32_t forget_err = 0u;
    for (size_t b = 0u; b < sizeof(wk_fwd.mem_q40_24); ++b) {
        if (((const uint8_t *)wk_fwd.mem_q40_24)[b] !=
            ((const uint8_t *)wk_never.mem_q40_24)[b]) {
            forget_err++;
        }
    }
    if (memcmp(wk_fwd.digest_sha256, wk_never.digest_sha256, 32u) != 0) forget_err++;

    /* Orthogonal 63-mode exact recall verification */
    WalshKerr64State wk_orth;
    hc_wk64_init(&wk_orth);
    for (uint32_t r = 0u; r < 63u; ++r) {
        assert(hc_wk64_bind(&wk_orth, s2_k[r], s2_v[r], +1) == HC_OK);
    }
    int64_t recall_max_err = 0;
    for (uint32_t r = 0u; r < 63u; ++r) {
        int32_t rec[64], v_wk[64];
        hc_wk64_dc_walsh_q12(s2_v[r], v_wk);
        int64_t ref[64];
        for (int i = 0; i < 64; ++i) ref[i] = v_wk[i];
        hc_fwht64_i64(ref);
        for (int i = 0; i < 64; ++i) {
            ref[i] = (ref[i] >= 0) ? ((ref[i] + 32LL) / 64LL) : ((ref[i] - 32LL) / 64LL);
        }
        assert(hc_wk64_recall(&wk_orth, s2_k[r], rec) == HC_OK);
        for (int i = 0; i < 64; ++i) {
            int64_t d = (int64_t)rec[i] - ref[i];
            if (d < 0) d = -d;
            if (d > recall_max_err) recall_max_err = d;
        }
    }
    uint64_t dt_s2 = hc_now_ns() - t_s2_0;
    assert(abelian_diff == 0u && forget_err == 0u && recall_max_err == 0);
    free(s2_k);
    free(s2_v);
    printf("[PASS S2] WalshKerr64_Q40_24(%zu B) | recs=%u unlearn=32 | abelian_diff=%u forget_err=%u orth63_recall_err=%lld | %llu ns\n",
           sizeof(WalshKerr64State), N_REC, abelian_diff, forget_err,
           (long long)recall_max_err, (unsigned long long)dt_s2);

    /* 3. Species S3: MRAILv4_PRSM01 */
    uint64_t t_s3_0 = hc_now_ns();
    const uint32_t N_STEPS = 1024u;
    const uint32_t STRIDE = 16u;
    MrailV4Rail rail;
    assert(hc_mrailv4_init(&rail, STRIDE, 1280u, 1u) == HC_OK);
    for (uint32_t s = 0u; s < N_STEPS; ++s) {
        if ((s & 31u) == 0u) {
            uint8_t tag[8];
            memcpy(tag, &s, 4);
            memcpy(tag + 4, &STRIDE, 4);
            assert(hc_mrailv4_append_track(&rail, "EPOCH_TRACK", tag, sizeof(tag)) == HC_OK);
        }
        uint16_t idx[4] = {
            (uint16_t)(s & 63u), (uint16_t)((s + 11u) & 63u),
            (uint16_t)((s + 23u) & 63u), (uint16_t)((s + 41u) & 63u)
        };
        int64_t del[4] = {
            (int64_t)(s + 1u) * 17LL, -((int64_t)(s & 31u) + 3LL),
            (int64_t)((s * 7u) & 255u), 4096LL
        };
        assert(hc_mrailv4_append_delta(&rail, 4u, idx, del) == HC_OK);
    }
    uint32_t bad_idx = 0u;
    assert(hc_mrailv4_verify_chain(&rail, &bad_idx) == HC_OK);

    uint32_t target = rail.hdr.n_entries - 5u;
    Prsm01State st_full, st_o1;
    uint32_t steps_full = 0u, steps_o1 = 0u;
    uint64_t t_rfull0 = hc_now_ns();
    assert(hc_mrailv4_replay_full(&rail, target, &st_full, &steps_full) == HC_OK);
    uint64_t dt_rfull = hc_now_ns() - t_rfull0;
    uint64_t t_ro1_0 = hc_now_ns();
    assert(hc_mrailv4_replay_o1(&rail, target, &st_o1, &steps_o1) == HC_OK);
    uint64_t dt_ro1 = hc_now_ns() - t_ro1_0;

    uint32_t replay_diff = 0u;
    for (size_t b = 0u; b < sizeof(Prsm01State); ++b) {
        if (((const uint8_t *)&st_full)[b] != ((const uint8_t *)&st_o1)[b]) replay_diff++;
    }
    assert(replay_diff == 0u && steps_o1 <= STRIDE + 2u);

    size_t prsm_cap = sizeof(Prsm01Header) + sizeof(MrailV4Header) +
                      rail.n_anchors * sizeof(Prsm01State) +
                      rail.hdr.n_entries * sizeof(MrailV4Entry);
    uint8_t *prsm_blob = (uint8_t *)malloc(prsm_cap);
    size_t prsm_len = 0u;
    assert(prsm_blob && hc_prsm01_serialize(&rail, prsm_blob, prsm_cap, &prsm_len) == HC_OK);

    MrailV4Rail restored;
    assert(hc_prsm01_deserialize(prsm_blob, prsm_len, &restored) == HC_OK);
    assert(memcmp(&rail.live_state, &restored.live_state, sizeof(Prsm01State)) == 0);
    hc_mrailv4_free(&restored);

    /* Tamper 1 bit in entry chain and verify rejection */
    size_t e_off = sizeof(Prsm01Header) + sizeof(MrailV4Header) +
                   rail.n_anchors * sizeof(Prsm01State) + sizeof(MrailV4Entry) + 12u;
    prsm_blob[e_off] ^= 0x10u;
    uint32_t mrail_tamper_rej = (hc_prsm01_deserialize(prsm_blob, prsm_len, &restored) != HC_OK) ? 1u : 0u;
    assert(mrail_tamper_rej == 1u);
    free(prsm_blob);
    uint64_t dt_s3 = hc_now_ns() - t_s3_0;
    printf("[PASS S3] MRAILv4_PRSM01 | steps=%u entries=%u anchors=%u prsm01=%zu B | full_steps=%u (%llu ns) vs o1_steps=%u (%llu ns) | replay_diff=%u tamper_rej=%u | %llu ns\n",
           N_STEPS, rail.hdr.n_entries, rail.n_anchors, prsm_len,
           steps_full, (unsigned long long)dt_rfull, steps_o1, (unsigned long long)dt_ro1,
           replay_diff, mrail_tamper_rej, (unsigned long long)dt_s3);
    hc_mrailv4_free(&rail);

    /* 4. Explicit Morphisms Phi_{1->2}, Phi_{2<->3}, Phi_{1->3} */
    HcMorph12Report m12;
    assert(hc_morph_s1_to_s2(&bank, 48u, &m12) == HC_OK);
    assert(m12.golay_healed_w3 == 48u && m12.softlist_hits == 48u);
    assert(m12.abelian_diff_bytes == 0u && m12.forget_err_bytes == 0u && m12.recall_max_err_q12 == 0);
    printf("[PASS MORPH 1->2] atoms=%u golay_w3=%u/48 softlist=%u/48 abelian_diff=%u forget_err=%u recall_err=%lld | %llu ns\n",
           m12.atoms_routed, m12.golay_healed_w3, m12.softlist_hits,
           m12.abelian_diff_bytes, m12.forget_err_bytes,
           (long long)m12.recall_max_err_q12, (unsigned long long)m12.elapsed_ns);

    HcMorph23Report m23;
    assert(hc_morph_s2_to_s3(512u, 16u, 400u, &m23) == HC_OK);
    assert(m23.replay_diff_bytes == 0u && m23.tamper_rejected == 1u && m23.live_diff_bytes == 0u);
    printf("[PASS MORPH 2<->3] steps=%u anchors=%u o1_steps=%u/%u replay_diff=%u tamper_rej=%u live_diff=%u prsm01=%u B | %llu ns\n",
           m23.steps_committed, m23.anchors_emitted, m23.o1_replay_steps,
           m23.full_replay_steps, m23.replay_diff_bytes, m23.tamper_rejected,
           m23.live_diff_bytes, m23.prsm01_bytes, (unsigned long long)m23.elapsed_ns);

    HcMorph13Report m13;
    assert(hc_morph_s1_to_s3(&bank, 64u, 16u, &m13) == HC_OK);
    assert(m13.golay_mismatches == 0u && m13.abelian_diff_bytes == 0u &&
           m13.forget_err_bytes == 0u && m13.replay_diff_bytes == 0u &&
           m13.tamper_rejected == 1u);
    printf("[PASS MORPH 1->3] queries=%u golay_mism=%u abelian_diff=%u forget_err=%u replay_diff=%u tamper_rej=%u prsm01=%u B | %llu ns\n",
           m13.queries_processed, m13.golay_mismatches, m13.abelian_diff_bytes,
           m13.forget_err_bytes, m13.replay_diff_bytes, m13.tamper_rejected,
           m13.prsm01_bytes, (unsigned long long)m13.elapsed_ns);

    hc_causwt8_bank_free(&bank);
    printf("=== ALL HYPERCODEC-QVEC TESTS PASSED ===\n");
    return 0;
}
