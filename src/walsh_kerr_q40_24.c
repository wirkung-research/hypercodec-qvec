/*
 * walsh_kerr_q40_24.c — Species S2: 64-Mode Integer FWHT / Kerr O(1) Associative Memory
 *                       with Q40.24 DC-Centered Outer-Product Abelian Updates
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "hypercodec_qvec.h"

#include <string.h>

#define HC_WK_INT64_GUARD 4611686018427387904LL /* 2^62 */

void hc_wk64_refresh_digest(WalshKerr64State *st) {
    if (!st) return;
    int64_t net_updates = st->bind_count - st->unlearn_count;
    uint8_t buf[sizeof(st->mem_q40_24) + sizeof(st->mode_energy_q40_24) + sizeof(int64_t)];
    size_t pos = 0u;
    memcpy(buf + pos, st->mem_q40_24, sizeof(st->mem_q40_24));
    pos += sizeof(st->mem_q40_24);
    memcpy(buf + pos, st->mode_energy_q40_24, sizeof(st->mode_energy_q40_24));
    pos += sizeof(st->mode_energy_q40_24);
    memcpy(buf + pos, &net_updates, sizeof(int64_t));
    pos += sizeof(int64_t);
    hc_sha256(buf, pos, st->digest_sha256);
}

void hc_wk64_init(WalshKerr64State *st) {
    if (!st) return;
    memset(st, 0, sizeof(*st));
    hc_wk64_refresh_digest(st);
}

void hc_wk64_dc_walsh_q12(const int32_t in_q12[64], int32_t out_wk_q12[64]) {
    int64_t w[64];
    for (int i = 0; i < 64; ++i) {
        int32_t v = in_q12[i];
        if (v > HC_Q12_CLIP) v = HC_Q12_CLIP;
        if (v < -HC_Q12_CLIP) v = -HC_Q12_CLIP;
        w[i] = (int64_t)v;
    }
    hc_fwht64_i64(w);
    w[0] = 0; /* Exact lossless Walsh-domain DC-centering */
    for (int i = 0; i < 64; ++i) {
        out_wk_q12[i] = (int32_t)w[i];
    }
}

int hc_wk64_bind(WalshKerr64State *st, const int32_t key_q12[64],
                 const int32_t val_q12[64], int32_t sign) {
    if (!st || !key_q12 || !val_q12) return HC_ERR_ARG;
    int64_t s = (sign >= 0) ? 1LL : -1LL;

    int32_t k_wk[64], v_wk[64];
    hc_wk64_dc_walsh_q12(key_q12, k_wk);
    hc_wk64_dc_walsh_q12(val_q12, v_wk);

    for (int i = 0; i < 64; ++i) {
        int64_t ki = (int64_t)k_wk[i];
        int64_t e_delta = s * ki * ki;
        int64_t ne = st->mode_energy_q40_24[i] + e_delta;
        if (ne > HC_WK_INT64_GUARD || ne < -HC_WK_INT64_GUARD) return HC_ERR_OVERFLOW;
        st->mode_energy_q40_24[i] = ne;

        for (int j = 0; j < 64; ++j) {
            int64_t delta = s * ki * (int64_t)v_wk[j];
            int64_t nv = st->mem_q40_24[i][j] + delta;
            if (nv > HC_WK_INT64_GUARD || nv < -HC_WK_INT64_GUARD) return HC_ERR_OVERFLOW;
            st->mem_q40_24[i][j] = nv;
        }
    }

    st->update_count += s;
    if (s > 0) st->bind_count++;
    else st->unlearn_count++;
    st->state_seq++;
    hc_wk64_refresh_digest(st);
    return HC_OK;
}

int hc_wk64_unlearn(WalshKerr64State *st, const int32_t key_q12[64],
                    const int32_t val_q12[64]) {
    return hc_wk64_bind(st, key_q12, val_q12, -1);
}

int hc_wk64_merge(WalshKerr64State *dst, const WalshKerr64State *a,
                  const WalshKerr64State *b) {
    if (!dst || !a || !b) return HC_ERR_ARG;
    for (int i = 0; i < 64; ++i) {
        int64_t ne = a->mode_energy_q40_24[i] + b->mode_energy_q40_24[i];
        if (ne > HC_WK_INT64_GUARD || ne < -HC_WK_INT64_GUARD) return HC_ERR_OVERFLOW;
        dst->mode_energy_q40_24[i] = ne;
        for (int j = 0; j < 64; ++j) {
            int64_t nv = a->mem_q40_24[i][j] + b->mem_q40_24[i][j];
            if (nv > HC_WK_INT64_GUARD || nv < -HC_WK_INT64_GUARD) return HC_ERR_OVERFLOW;
            dst->mem_q40_24[i][j] = nv;
        }
    }
    dst->update_count = a->update_count + b->update_count;
    dst->bind_count = a->bind_count + b->bind_count;
    dst->unlearn_count = a->unlearn_count + b->unlearn_count;
    dst->state_seq = a->state_seq + b->state_seq;
    hc_wk64_refresh_digest(dst);
    return HC_OK;
}

int hc_wk64_recall(const WalshKerr64State *st, const int32_t key_q12[64],
                   int32_t out_val_q12[64]) {
    if (!st || !key_q12 || !out_val_q12) return HC_ERR_ARG;
    int32_t k_wk[64];
    hc_wk64_dc_walsh_q12(key_q12, k_wk);

    __int128 norm2 = 0;
    for (int i = 1; i < 64; ++i) {
        norm2 += (__int128)k_wk[i] * (__int128)k_wk[i];
    }
    if (norm2 == 0) {
        memset(out_val_q12, 0, 64u * sizeof(int32_t));
        return HC_OK;
    }

    int64_t v_wk[64];
    v_wk[0] = 0;
    __int128 half = norm2 >> 1;
    for (int j = 1; j < 64; ++j) {
        __int128 acc = 0;
        for (int i = 1; i < 64; ++i) {
            acc += (__int128)st->mem_q40_24[i][j] * (__int128)k_wk[i];
        }
        if (acc >= 0) v_wk[j] = (int64_t)((acc + half) / norm2);
        else v_wk[j] = (int64_t)((acc - half) / norm2);
    }

    hc_fwht64_i64(v_wk);
    for (int i = 0; i < 64; ++i) {
        int64_t q = (v_wk[i] >= 0) ? ((v_wk[i] + 32LL) / 64LL) : ((v_wk[i] - 32LL) / 64LL);
        if (q > 2147483647LL) q = 2147483647LL;
        if (q < -2147483648LL) q = -2147483648LL;
        out_val_q12[i] = (int32_t)q;
    }
    return HC_OK;
}
