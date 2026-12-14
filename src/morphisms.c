/*
 * morphisms.c — Explicit C11 Transformation Morphisms (Phi_{1->2}, Phi_{2<->3}, Phi_{1->3})
 *               Coupling CAUSWT8/Golay24, WalshKerr64/Q40.24, and MRAILv4/PRSM01
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "hypercodec_qvec.h"

#include <stdlib.h>
#include <string.h>

static void atom_to_wk64_kv(const CauswtV8Atom *at, uint32_t bucket,
                            int32_t out_key_q12[64], int32_t out_val_q12[64]) {
    /* Orthogonal Walsh basis row in 1..63 derived from healed Golay bucket + view_class */
    uint32_t row = (bucket % 63u) + 1u;
    for (int i = 0; i < 64; ++i) {
        uint32_t par = hc_popcnt32_0mul(row & (uint32_t)i) & 1u;
        out_key_q12[i] = par ? -HC_Q12_ONE : HC_Q12_ONE;
    }
    int8_t trits[256];
    hc_unpack_trit256(at->g_trit_256, trits);
    for (int i = 0; i < 64; ++i) {
        int32_t bit = ((at->u_bits_256[i >> 3] >> (i & 7u)) & 1u) ? 1 : -1;
        int32_t tsum = (int32_t)trits[i] + (int32_t)trits[i + 64] + (int32_t)trits[i + 128];
        out_val_q12[i] = (bit * 512) + (tsum * 256);
    }
}

int hc_morph_s1_to_s2(const Causwt8Bank *bank, uint32_t n_atoms, HcMorph12Report *rep) {
    if (!bank || !rep || n_atoms == 0u || n_atoms > bank->n_atoms) return HC_ERR_ARG;
    uint64_t t0 = hc_now_ns();
    memset(rep, 0, sizeof(*rep));

    WalshKerr64State fwd, rev, part_a, part_b, merged;
    hc_wk64_init(&fwd);
    hc_wk64_init(&rev);
    hc_wk64_init(&part_a);
    hc_wk64_init(&part_b);
    hc_wk64_init(&merged);

    uint32_t limit = n_atoms < 48u ? n_atoms : 48u;
    int32_t (*keys)[64] = (int32_t (*)[64])calloc(limit, sizeof(int32_t[64]));
    int32_t (*vals)[64] = (int32_t (*)[64])calloc(limit, sizeof(int32_t[64]));
    if (!keys || !vals) {
        free(keys);
        free(vals);
        return HC_ERR_NOMEM;
    }

    uint32_t healed_w3 = 0u;
    uint32_t soft_hits = 0u;

    for (uint32_t i = 0u; i < limit; ++i) {
        const Causwt24Desc *d = &bank->descs[i];
        uint32_t orig_bkt = (d->golay_cw24 >> 12) & 0xFFFu;
        /* Inject 3-bit burst error and heal via 0-MUL Golay24 hard decoder */
        uint32_t err3 = (1u << (i % 24u)) ^ (1u << ((i + 5u) % 24u)) ^ (1u << ((i + 13u) % 24u));
        uint32_t cw_noisy = d->golay_cw24 ^ err3;
        int32_t wt = 0;
        uint32_t cw_healed = 0u;
        int32_t dec = hc_golay24_decode_hard_0mul(cw_noisy, &cw_healed, &wt);
        if (dec == (int32_t)orig_bkt && wt == 3) healed_w3++;

        /* Inject 4-bit noise on query topic projection and recover bucket via SoftList64 */
        int64_t uw[256];
        memset(uw, 0, sizeof(uw));
        for (int k = 0; k < 24; ++k) {
            uint32_t bit = (d->golay_cw24 >> k) & 1u;
            uw[bank->golay.hdr.proj_idx[k]] = bit ? 4096LL : -4096LL;
        }
        for (int f = 0; f < 4; ++f) {
            uint8_t idx = bank->golay.hdr.proj_idx[(i + (uint32_t)f * 5u) % 24u];
            uw[idx] = -uw[idx] / 8; /* weak soft flip */
        }
        uint16_t sbuckets[HC_SOFTLIST_MAX];
        uint32_t nb = hc_golay24_softlist64(uw, &bank->golay, NULL, 16u, sbuckets);
        for (uint32_t j = 0u; j < nb; ++j) {
            if ((uint32_t)sbuckets[j] == orig_bkt) { soft_hits++; break; }
        }

        atom_to_wk64_kv(&bank->atoms[i], orig_bkt, keys[i], vals[i]);
        hc_wk64_bind(&fwd, keys[i], vals[i], +1);
        if (i < limit / 2u) hc_wk64_bind(&part_a, keys[i], vals[i], +1);
        else hc_wk64_bind(&part_b, keys[i], vals[i], +1);
    }

    for (uint32_t i = limit; i > 0u; --i) {
        hc_wk64_bind(&rev, keys[i - 1u], vals[i - 1u], +1);
    }
    hc_wk64_merge(&merged, &part_b, &part_a);

    uint32_t ab_diff = 0u;
    for (size_t b = 0u; b < sizeof(fwd.mem_q40_24); ++b) {
        uint8_t x = ((const uint8_t *)fwd.mem_q40_24)[b];
        uint8_t y = ((const uint8_t *)rev.mem_q40_24)[b];
        uint8_t z = ((const uint8_t *)merged.mem_q40_24)[b];
        if (x != y || x != z) ab_diff++;
    }

    /* Exact surgical unlearn of item 0 */
    WalshKerr64State never0;
    hc_wk64_init(&never0);
    for (uint32_t i = 1u; i < limit; ++i) {
        hc_wk64_bind(&never0, keys[i], vals[i], +1);
    }
    hc_wk64_unlearn(&fwd, keys[0], vals[0]);

    uint32_t f_err = 0u;
    for (size_t b = 0u; b < sizeof(fwd.mem_q40_24); ++b) {
        if (((const uint8_t *)fwd.mem_q40_24)[b] != ((const uint8_t *)never0.mem_q40_24)[b]) {
            f_err++;
        }
    }

    /* Associative recall check on orthogonal Walsh-key subset */
    int64_t max_rec_err = 0;
    if (limit >= 2u) {
        WalshKerr64State orth;
        hc_wk64_init(&orth);
        int32_t ok[64], ov[64], rec[64];
        for (int r = 0; r < 64; ++r) {
            uint32_t par = hc_popcnt32_0mul(3u & (uint32_t)r) & 1u;
            ok[r] = par ? -HC_Q12_ONE : HC_Q12_ONE;
            ov[r] = vals[1][r];
        }
        /* Zero DC mean of ov explicitly */
        int64_t sum = 0;
        for (int r = 0; r < 64; ++r) sum += ov[r];
        ov[0] -= (int32_t)(sum);
        int32_t ov_wk[64];
        hc_wk64_dc_walsh_q12(ov, ov_wk);
        int64_t ov_rec_ref[64];
        for (int r = 0; r < 64; ++r) ov_rec_ref[r] = ov_wk[r];
        hc_fwht64_i64(ov_rec_ref);
        for (int r = 0; r < 64; ++r) ov_rec_ref[r] >>= 6;

        hc_wk64_bind(&orth, ok, ov, +1);
        hc_wk64_recall(&orth, ok, rec);
        for (int r = 0; r < 64; ++r) {
            int64_t d = (int64_t)rec[r] - ov_rec_ref[r];
            if (d < 0) d = -d;
            if (d > max_rec_err) max_rec_err = d;
        }
    }

    free(keys);
    free(vals);

    rep->atoms_routed = limit;
    rep->golay_healed_w3 = healed_w3;
    rep->softlist_hits = soft_hits;
    rep->abelian_diff_bytes = ab_diff;
    rep->forget_err_bytes = f_err;
    rep->recall_max_err_q12 = max_rec_err;
    rep->elapsed_ns = hc_now_ns() - t0;
    return HC_OK;
}

int hc_morph_s2_to_s3(uint32_t n_steps, uint32_t anchor_stride, uint32_t target_seq,
                      HcMorph23Report *rep) {
    if (!rep || n_steps < 16u || anchor_stride == 0u) return HC_ERR_ARG;
    uint64_t t0 = hc_now_ns();
    memset(rep, 0, sizeof(*rep));

    MrailV4Rail rail;
    uint32_t cap = n_steps + (n_steps / anchor_stride) + 32u;
    int rc = hc_mrailv4_init(&rail, anchor_stride, cap, 2u);
    if (rc != HC_OK) return rc;

    WalshKerr64State wk;
    hc_wk64_init(&wk);

    for (uint32_t s = 0u; s < n_steps; ++s) {
        int32_t kq[64], vq[64];
        uint32_t row = (s % 63u) + 1u;
        for (int i = 0; i < 64; ++i) {
            uint32_t par = hc_popcnt32_0mul(row & (uint32_t)i) & 1u;
            kq[i] = par ? -HC_Q12_ONE : HC_Q12_ONE;
            vq[i] = (int32_t)(((int64_t)((s * 17u + (uint32_t)i * 31u) % 512u)) - 256);
        }
        int32_t before_diag[4];
        for (int d = 0; d < 4; ++d) before_diag[d] = (int32_t)(wk.mode_energy_q40_24[(row + (uint32_t)d) & 63u] >> 12);

        hc_wk64_bind(&wk, kq, vq, +1);

        uint16_t lidx[4];
        int64_t ldel[4];
        for (int d = 0; d < 4; ++d) {
            uint32_t idx = (row + (uint32_t)d) & 63u;
            lidx[d] = (uint16_t)idx;
            int32_t after = (int32_t)(wk.mode_energy_q40_24[idx] >> 12);
            ldel[d] = (int64_t)(after - before_diag[d]) + (int64_t)vq[d];
        }
        rc = hc_mrailv4_append_delta(&rail, 4u, lidx, ldel);
        if (rc != HC_OK) { hc_mrailv4_free(&rail); return rc; }
    }

    if (target_seq >= rail.hdr.n_entries) target_seq = rail.hdr.n_entries - 1u;
    Prsm01State st_full, st_o1;
    uint32_t full_steps = 0u, o1_steps = 0u;
    hc_mrailv4_replay_full(&rail, target_seq, &st_full, &full_steps);
    hc_mrailv4_replay_o1(&rail, target_seq, &st_o1, &o1_steps);

    uint32_t rdiff = 0u;
    for (size_t b = 0u; b < sizeof(Prsm01State); ++b) {
        if (((const uint8_t *)&st_full)[b] != ((const uint8_t *)&st_o1)[b]) rdiff++;
    }

    size_t cap_blob = sizeof(Prsm01Header) + sizeof(MrailV4Header) +
                      (size_t)rail.n_anchors * sizeof(Prsm01State) +
                      (size_t)rail.hdr.n_entries * sizeof(MrailV4Entry);
    uint8_t *blob = (uint8_t *)malloc(cap_blob);
    size_t blob_len = 0u;
    uint32_t tamper_rej = 0u;
    uint32_t live_diff = 0u;

    if (blob && hc_prsm01_serialize(&rail, blob, cap_blob, &blob_len) == HC_OK) {
        MrailV4Rail restored;
        if (hc_prsm01_deserialize(blob, blob_len, &restored) == HC_OK) {
            for (size_t b = 0u; b < sizeof(Prsm01State); ++b) {
                if (((const uint8_t *)&rail.live_state)[b] !=
                    ((const uint8_t *)&restored.live_state)[b]) {
                    live_diff++;
                }
            }
            hc_mrailv4_free(&restored);
        } else {
            live_diff = 1u;
        }
        /* Tamper 1 bit in serialized rail entry payload and verify rejection */
        size_t tamper_off = sizeof(Prsm01Header) + sizeof(MrailV4Header) +
                            (size_t)rail.n_anchors * sizeof(Prsm01State) + 40u;
        if (tamper_off < blob_len) {
            blob[tamper_off] ^= 0x01u;
            MrailV4Rail bad;
            if (hc_prsm01_deserialize(blob, blob_len, &bad) != HC_OK) tamper_rej = 1u;
            else hc_mrailv4_free(&bad);
        }
    }
    free(blob);

    rep->steps_committed = n_steps;
    rep->anchors_emitted = rail.n_anchors;
    rep->o1_replay_steps = o1_steps;
    rep->full_replay_steps = full_steps;
    rep->replay_diff_bytes = rdiff;
    rep->tamper_rejected = tamper_rej;
    rep->live_diff_bytes = live_diff;
    rep->prsm01_bytes = (uint32_t)blob_len;
    rep->elapsed_ns = hc_now_ns() - t0;

    hc_mrailv4_free(&rail);
    return HC_OK;
}

int hc_morph_s1_to_s3(const Causwt8Bank *bank, uint32_t n_queries, uint32_t anchor_stride,
                      HcMorph13Report *rep) {
    if (!bank || !rep || n_queries == 0u || anchor_stride == 0u) return HC_ERR_ARG;
    uint64_t t0 = hc_now_ns();
    memset(rep, 0, sizeof(*rep));

    WalshKerr64State wk_fwd, wk_rev;
    hc_wk64_init(&wk_fwd);
    hc_wk64_init(&wk_rev);

    MrailV4Rail rail;
    uint32_t cap = n_queries * 2u + (n_queries / anchor_stride) + 32u;
    int rc = hc_mrailv4_init(&rail, anchor_stride, cap, 3u);
    if (rc != HC_OK) return rc;

    uint32_t limit = n_queries < bank->n_atoms ? n_queries : bank->n_atoms;
    int32_t (*keys)[64] = (int32_t (*)[64])calloc(limit, sizeof(int32_t[64]));
    int32_t (*vals)[64] = (int32_t (*)[64])calloc(limit, sizeof(int32_t[64]));
    if (!keys || !vals) {
        free(keys);
        free(vals);
        hc_mrailv4_free(&rail);
        return HC_ERR_NOMEM;
    }

    uint32_t golay_mism = 0u;
    for (uint32_t q = 0u; q < limit; ++q) {
        const Causwt24Desc *d = &bank->descs[q];
        uint32_t expect_bkt = (d->golay_cw24 >> 12) & 0xFFFu;
        uint32_t err_w2 = (1u << (q % 24u)) ^ (1u << ((q + 9u) % 24u));
        int32_t wt = 0;
        uint32_t dec_bkt = hc_golay24_decode_lut_0mul(d->golay_cw24 ^ err_w2, &bank->golay, &wt);
        if (dec_bkt != expect_bkt) golay_mism++;

        atom_to_wk64_kv(&bank->atoms[q], dec_bkt, keys[q], vals[q]);
        hc_wk64_bind(&wk_fwd, keys[q], vals[q], +1);

        uint16_t lidx[4] = {
            (uint16_t)(dec_bkt & 63u),
            (uint16_t)((dec_bkt + 17u) & 63u),
            (uint16_t)((dec_bkt + 31u) & 63u),
            (uint16_t)((dec_bkt + 47u) & 63u)
        };
        int64_t ldel[4] = {
            (int64_t)vals[q][0], (int64_t)vals[q][1],
            (int64_t)vals[q][2], (int64_t)vals[q][3]
        };
        hc_mrailv4_append_track(&rail, "S1_GOLAY_ROUTE", (const uint8_t *)&d->atom_hash, 4u);
        hc_mrailv4_append_delta(&rail, 4u, lidx, ldel);
    }

    for (uint32_t q = limit; q > 0u; --q) {
        hc_wk64_bind(&wk_rev, keys[q - 1u], vals[q - 1u], +1);
    }
    uint32_t ab_diff = 0u;
    for (size_t b = 0u; b < sizeof(wk_fwd.mem_q40_24); ++b) {
        if (((const uint8_t *)wk_fwd.mem_q40_24)[b] != ((const uint8_t *)wk_rev.mem_q40_24)[b]) {
            ab_diff++;
        }
    }

    /* Unlearn last query record in both S2 and S3 and compare state parity */
    WalshKerr64State wk_without_last;
    hc_wk64_init(&wk_without_last);
    for (uint32_t q = 0u; q + 1u < limit; ++q) {
        hc_wk64_bind(&wk_without_last, keys[q], vals[q], +1);
    }
    hc_wk64_unlearn(&wk_fwd, keys[limit - 1u], vals[limit - 1u]);
    uint32_t f_err = 0u;
    for (size_t b = 0u; b < sizeof(wk_fwd.mem_q40_24); ++b) {
        if (((const uint8_t *)wk_fwd.mem_q40_24)[b] !=
            ((const uint8_t *)wk_without_last.mem_q40_24)[b]) {
            f_err++;
        }
    }

    uint32_t mid_seq = rail.hdr.n_entries / 2u;
    Prsm01State st_full, st_o1;
    hc_mrailv4_replay_full(&rail, mid_seq, &st_full, NULL);
    hc_mrailv4_replay_o1(&rail, mid_seq, &st_o1, NULL);
    uint32_t rdiff = 0u;
    for (size_t b = 0u; b < sizeof(Prsm01State); ++b) {
        if (((const uint8_t *)&st_full)[b] != ((const uint8_t *)&st_o1)[b]) rdiff++;
    }

    size_t cap_blob = sizeof(Prsm01Header) + sizeof(MrailV4Header) +
                      (size_t)rail.n_anchors * sizeof(Prsm01State) +
                      (size_t)rail.hdr.n_entries * sizeof(MrailV4Entry);
    uint8_t *blob = (uint8_t *)malloc(cap_blob);
    size_t blob_len = 0u;
    uint32_t tamper_rej = 0u;
    if (blob && hc_prsm01_serialize(&rail, blob, cap_blob, &blob_len) == HC_OK) {
        blob[blob_len - 1u] ^= 0x80u;
        MrailV4Rail bad;
        if (hc_prsm01_deserialize(blob, blob_len, &bad) != HC_OK) tamper_rej = 1u;
        else hc_mrailv4_free(&bad);
    }
    free(blob);
    free(keys);
    free(vals);
    hc_mrailv4_free(&rail);

    rep->queries_processed = limit;
    rep->golay_mismatches = golay_mism;
    rep->abelian_diff_bytes = ab_diff;
    rep->forget_err_bytes = f_err;
    rep->replay_diff_bytes = rdiff;
    rep->tamper_rejected = tamper_rej;
    rep->prsm01_bytes = (uint32_t)blob_len;
    rep->elapsed_ns = hc_now_ns() - t0;
    return HC_OK;
}
