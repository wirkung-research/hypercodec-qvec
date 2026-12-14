/*
 * causwt8_golay24.c — Species S1: CAUSWT (24 B) / CASEG2 (64 B) 8-View Codec +
 *                     0-MUL Extended Binary Golay [24,12,8] & SoftList64 Router
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "hypercodec_qvec.h"

#include <stdlib.h>
#include <string.h>

/* Canonical symmetric self-dual Extended Golay [24,12,8] matrix B_12 (B=B^T, B^2=I_12, d_min=8) */
static const uint16_t HC_GOLAY_B12[12] = {
    0xFFEu, 0x477u, 0xA3Bu, 0xD1Du,
    0x68Fu, 0xB47u, 0xDA3u, 0xED1u,
    0x769u, 0x3B5u, 0x1DBu, 0x8EDu
};

/* Pure 0-MUL binary GF(2) matrix-vector product x12 * B_12 via shift-mask-XOR */
static inline uint32_t golay_mul_b_0mul(uint32_t x12) {
    uint32_t acc = 0u;
    for (int i = 0; i < 12; ++i) {
        uint32_t mask = 0u - ((x12 >> i) & 1u);
        acc ^= ((uint32_t)HC_GOLAY_B12[i] & mask);
    }
    return acc & 0xFFFu;
}

uint32_t hc_golay24_encode_0mul(uint32_t msg12) {
    uint32_t m = msg12 & 0xFFFu;
    return (m << 12) | golay_mul_b_0mul(m);
}

/* Pure 0-MUL algebraic IMLD decoder for Extended Golay [24,12,8] */
int32_t hc_golay24_decode_hard_0mul(uint32_t r24, uint32_t *out_cw24, int32_t *out_weight) {
    uint32_t r = r24 & 0xFFFFFFu;
    uint32_t r_hi = (r >> 12) & 0xFFFu;
    uint32_t r_lo = r & 0xFFFu;
    uint32_t s = r_lo ^ golay_mul_b_0mul(r_hi);
    uint32_t ws = hc_popcnt32_0mul(s);
    if (ws <= 3u) {
        uint32_t cw = r ^ s;
        if (out_cw24) *out_cw24 = cw;
        if (out_weight) *out_weight = (int32_t)ws;
        return (int32_t)((cw >> 12) & 0xFFFu);
    }
    for (int i = 0; i < 12; ++i) {
        uint32_t si = s ^ (uint32_t)HC_GOLAY_B12[i];
        uint32_t wsi = hc_popcnt32_0mul(si);
        if (wsi <= 2u) {
            uint32_t err = (1u << (12 + i)) | si;
            uint32_t cw = r ^ err;
            if (out_cw24) *out_cw24 = cw;
            if (out_weight) *out_weight = (int32_t)(wsi + 1u);
            return (int32_t)((cw >> 12) & 0xFFFu);
        }
    }
    uint32_t s2 = golay_mul_b_0mul(s);
    uint32_t ws2 = hc_popcnt32_0mul(s2);
    if (ws2 <= 3u) {
        uint32_t cw = r ^ (s2 << 12);
        if (out_cw24) *out_cw24 = cw;
        if (out_weight) *out_weight = (int32_t)ws2;
        return (int32_t)((cw >> 12) & 0xFFFu);
    }
    for (int i = 0; i < 12; ++i) {
        uint32_t s2i = s2 ^ (uint32_t)HC_GOLAY_B12[i];
        uint32_t ws2i = hc_popcnt32_0mul(s2i);
        if (ws2i <= 2u) {
            uint32_t err = (s2i << 12) | (1u << i);
            uint32_t cw = r ^ err;
            if (out_cw24) *out_cw24 = cw;
            if (out_weight) *out_weight = (int32_t)(ws2i + 1u);
            return (int32_t)((cw >> 12) & 0xFFFu);
        }
    }
    if (out_cw24) *out_cw24 = r;
    if (out_weight) *out_weight = 4;
    return HC_ERR_UNCORR;
}

static inline uint32_t golay_syndrome_0mul(uint32_t w24, const uint32_t h_rows12[12]) {
    uint32_t syn = 0u;
    for (int b = 0; b < 12; ++b) {
        uint32_t par = hc_popcnt32_0mul(w24 & h_rows12[b]) & 1u;
        syn |= (par << b);
    }
    return syn;
}

void hc_golay24_init_table(Golay24Table *tbl, const uint8_t proj_idx[24]) {
    memset(tbl, 0, sizeof(*tbl));
    memcpy(tbl->hdr.magic, "GOLAY24I", 8);
    tbl->hdr.n_buckets = HC_GOLAY_BUCKETS;
    if (proj_idx) {
        memcpy(tbl->hdr.proj_idx, proj_idx, 24);
    } else {
        for (uint32_t k = 0; k < 24u; ++k) tbl->hdr.proj_idx[k] = (uint8_t)k;
    }

    /* H = [B | I_12] since B == B^T */
    for (int b = 0; b < 12; ++b) {
        tbl->h_rows12[b] = ((uint32_t)HC_GOLAY_B12[b] << 12) | (1u << b);
    }
    for (uint32_t m = 0; m < HC_GOLAY_BUCKETS; ++m) {
        tbl->cw24_4096[m] = hc_golay24_encode_0mul(m);
        tbl->syn_lut4096[m] = 0x80000000u; /* weight-4 coset sentinel */
    }

    /* Enumerate all 1 + 24 + 276 + 2024 = 2325 correctable error patterns (w <= 3) */
    tbl->syn_lut4096[0] = 0u;
    for (int i = 0; i < 24; ++i) {
        uint32_t e1 = 1u << i;
        uint32_t s1 = golay_syndrome_0mul(e1, tbl->h_rows12);
        tbl->syn_lut4096[s1] = e1 | (1u << 24);
    }
    for (int i = 0; i < 24; ++i) {
        for (int j = i + 1; j < 24; ++j) {
            uint32_t e2 = (1u << i) | (1u << j);
            uint32_t s2 = golay_syndrome_0mul(e2, tbl->h_rows12);
            tbl->syn_lut4096[s2] = e2 | (2u << 24);
        }
    }
    for (int i = 0; i < 24; ++i) {
        for (int j = i + 1; j < 24; ++j) {
            for (int k = j + 1; k < 24; ++k) {
                uint32_t e3 = (1u << i) | (1u << j) | (1u << k);
                uint32_t s3 = golay_syndrome_0mul(e3, tbl->h_rows12);
                tbl->syn_lut4096[s3] = e3 | (3u << 24);
            }
        }
    }
}

uint32_t hc_golay24_decode_lut_0mul(uint32_t r24, const Golay24Table *tbl, int32_t *out_weight) {
    uint32_t w = r24 & 0xFFFFFFu;
    uint32_t syn = golay_syndrome_0mul(w, tbl->h_rows12);
    uint32_t entry = tbl->syn_lut4096[syn];
    if (entry & 0x80000000u) {
        /* Weight-4 tie-break via single-bit flip for deterministic unique coset */
        uint32_t w1 = w ^ 1u;
        uint32_t syn1 = golay_syndrome_0mul(w1, tbl->h_rows12);
        uint32_t e1 = tbl->syn_lut4096[syn1];
        if (out_weight) *out_weight = 4;
        w = (e1 & 0x80000000u) ? w1 : (w1 ^ (e1 & 0xFFFFFFu));
    } else {
        if (out_weight) *out_weight = (int32_t)((entry >> 24) & 7u);
        w ^= (entry & 0xFFFFFFu);
    }
    return (w >> 12) & 0xFFFu;
}

uint32_t hc_golay24_audit_all_w3(uint32_t msg12) {
    uint32_t m = msg12 & 0xFFFu;
    uint32_t cw = hc_golay24_encode_0mul(m);
    uint32_t ok = 0u;
    uint32_t rec = 0u;
    int32_t wt = -1;

    if (hc_golay24_decode_hard_0mul(cw, &rec, &wt) == (int32_t)m && rec == cw && wt == 0) ok++;
    for (int i = 0; i < 24; ++i) {
        if (hc_golay24_decode_hard_0mul(cw ^ (1u << i), &rec, &wt) == (int32_t)m &&
            rec == cw && wt == 1) ok++;
    }
    for (int i = 0; i < 24; ++i) {
        for (int j = i + 1; j < 24; ++j) {
            uint32_t e = (1u << i) | (1u << j);
            if (hc_golay24_decode_hard_0mul(cw ^ e, &rec, &wt) == (int32_t)m &&
                rec == cw && wt == 2) ok++;
        }
    }
    for (int i = 0; i < 24; ++i) {
        for (int j = i + 1; j < 24; ++j) {
            for (int k = j + 1; k < 24; ++k) {
                uint32_t e = (1u << i) | (1u << j) | (1u << k);
                if (hc_golay24_decode_hard_0mul(cw ^ e, &rec, &wt) == (int32_t)m &&
                    rec == cw && wt == 3) ok++;
            }
        }
    }
    return ok; /* 1 + 24 + 276 + 2024 = 2325 */
}

/* 0-MUL Conway-Sloane SoftList64 Decoder (6x16 nibble LUT = 384 B in L1D) */
uint32_t hc_golay24_softlist64(const int64_t uw[256], const Golay24Table *tbl,
                               const uint64_t occ_bits[64], uint32_t list_k,
                               uint16_t out_buckets[HC_SOFTLIST_MAX]) {
    if (!uw || !tbl || !out_buckets || list_k == 0u) return 0u;
    if (list_k > HC_SOFTLIST_MAX) list_k = HC_SOFTLIST_MAX;

    uint32_t w24 = 0u;
    for (int k = 0; k < 24; ++k) {
        if (uw[tbl->hdr.proj_idx[k]] >= 0) w24 |= (1u << k);
    }
    uint32_t b0 = hc_golay24_decode_lut_0mul(w24, tbl, NULL);

    /* Build 6 x 16 signed nibble LUT without multiplications (shift << 2) */
    int32_t g_nib_lut[6][16];
    for (int nb = 0; nb < 6; ++nb) {
        int base = nb << 2;
        int32_t w0 = (int32_t)uw[tbl->hdr.proj_idx[base]];
        int32_t w1 = (int32_t)uw[tbl->hdr.proj_idx[base + 1]];
        int32_t w2 = (int32_t)uw[tbl->hdr.proj_idx[base + 2]];
        int32_t w3 = (int32_t)uw[tbl->hdr.proj_idx[base + 3]];
        for (int m = 0; m < 16; ++m) {
            g_nib_lut[nb][m] = ((m & 1) ? w0 : -w0) +
                               ((m & 2) ? w1 : -w1) +
                               ((m & 4) ? w2 : -w2) +
                               ((m & 8) ? w3 : -w3);
        }
    }

    int32_t  top_sc[HC_SOFTLIST_MAX];
    uint16_t top_b[HC_SOFTLIST_MAX];
    uint32_t n_top = 0u;
    uint32_t min_idx = 0u;
    int32_t  min_sc = -2147483647;

    for (uint32_t b = 0u; b < HC_GOLAY_BUCKETS; ++b) {
        if (occ_bits && !((occ_bits[b >> 6] >> (b & 63u)) & 1ULL)) continue;
        uint32_t cw = tbl->cw24_4096[b];
        int32_t sc = g_nib_lut[0][cw & 15u] +
                     g_nib_lut[1][(cw >> 4) & 15u] +
                     g_nib_lut[2][(cw >> 8) & 15u] +
                     g_nib_lut[3][(cw >> 12) & 15u] +
                     g_nib_lut[4][(cw >> 16) & 15u] +
                     g_nib_lut[5][(cw >> 20) & 15u];
        if (n_top < list_k) {
            top_sc[n_top] = sc;
            top_b[n_top] = (uint16_t)b;
            n_top++;
            if (n_top == list_k) {
                min_idx = 0u;
                min_sc = top_sc[0];
                for (uint32_t j = 1u; j < n_top; ++j) {
                    if (top_sc[j] < min_sc) { min_sc = top_sc[j]; min_idx = j; }
                }
            }
        } else if (sc > min_sc) {
            top_sc[min_idx] = sc;
            top_b[min_idx] = (uint16_t)b;
            min_idx = 0u;
            min_sc = top_sc[0];
            for (uint32_t j = 1u; j < n_top; ++j) {
                if (top_sc[j] < min_sc) { min_sc = top_sc[j]; min_idx = j; }
            }
        }
    }

    /* Sort descending by soft score (insertion sort on <= 64 entries) */
    for (uint32_t i = 1u; i < n_top; ++i) {
        int32_t sc = top_sc[i];
        uint16_t bk = top_b[i];
        uint32_t j = i;
        while (j > 0u && top_sc[j - 1u] < sc) {
            top_sc[j] = top_sc[j - 1u];
            top_b[j] = top_b[j - 1u];
            j--;
        }
        top_sc[j] = sc;
        top_b[j] = bk;
    }

    int b0_present = 0;
    for (uint32_t i = 0u; i < n_top; ++i) {
        out_buckets[i] = top_b[i];
        if ((uint32_t)top_b[i] == b0) b0_present = 1;
    }
    if (!b0_present && (!occ_bits || ((occ_bits[b0 >> 6] >> (b0 & 63u)) & 1ULL))) {
        if (n_top < list_k) {
            out_buckets[n_top++] = (uint16_t)b0;
        } else if (n_top > 0u) {
            out_buckets[n_top - 1u] = (uint16_t)b0;
        }
    }
    return n_top;
}

/* Four-Russians 64x16 Nibble-LUT for u_bits_256 */
static void build_u_nib_lut(const int64_t uw[256], int32_t lut[64][16]) {
    for (int n = 0; n < 64; ++n) {
        int base = n << 2;
        int32_t w0 = (int32_t)uw[base];
        int32_t w1 = (int32_t)uw[base + 1];
        int32_t w2 = (int32_t)uw[base + 2];
        int32_t w3 = (int32_t)uw[base + 3];
        int32_t *row = lut[n];
        for (int m = 0; m < 16; ++m) {
            row[m] = ((m & 1) ? w0 : -w0) +
                     ((m & 2) ? w1 : -w1) +
                     ((m & 4) ? w2 : -w2) +
                     ((m & 8) ? w3 : -w3);
        }
    }
}

static inline int64_t dot_bits256_nib_i64(const uint8_t bits32[32], const int32_t lut[64][16]) {
    int64_t acc = 0;
    for (int b = 0; b < 32; ++b) {
        uint8_t v = bits32[b];
        acc += (int64_t)lut[b << 1][v & 15u] + (int64_t)lut[(b << 1) | 1][v >> 4];
    }
    return acc;
}

/* Four-Russians 51x256 3^5 Trit Byte-LUT for g_trit_256 (0-MUL inner loop) */
static void build_g_trit_lut(const int64_t xw[256], int32_t lut[51][256]) {
    for (int b = 0; b < 51; ++b) {
        int base = b * 5;
        int32_t x0 = (int32_t)xw[base];
        int32_t x1 = (int32_t)xw[base + 1];
        int32_t x2 = (int32_t)xw[base + 2];
        int32_t x3 = (int32_t)xw[base + 3];
        int32_t x4 = (int32_t)xw[base + 4];
        int32_t *row = lut[b];
        int idx = 0;
        for (int d4 = -1; d4 <= 1; ++d4) {
            int32_t s4 = (d4 == 1) ? x4 : ((d4 == -1) ? -x4 : 0);
            for (int d3 = -1; d3 <= 1; ++d3) {
                int32_t s3 = s4 + ((d3 == 1) ? x3 : ((d3 == -1) ? -x3 : 0));
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int32_t s2 = s3 + ((d2 == 1) ? x2 : ((d2 == -1) ? -x2 : 0));
                    for (int d1 = -1; d1 <= 1; ++d1) {
                        int32_t s1 = s2 + ((d1 == 1) ? x1 : ((d1 == -1) ? -x1 : 0));
                        row[idx++] = s1 - x0;
                        row[idx++] = s1;
                        row[idx++] = s1 + x0;
                    }
                }
            }
        }
        for (int pad = idx; pad < 256; ++pad) row[pad] = 0;
    }
}

static inline int64_t dot_trit256_lut_i64(const uint8_t packed_52b[52],
                                          const int32_t lut[51][256],
                                          int64_t x255) {
    int64_t acc = 0;
    for (int b = 0; b < 51; ++b) {
        acc += (int64_t)lut[b][packed_52b[b]];
    }
    uint32_t vl = (uint32_t)packed_52b[51];
    if (vl == 2u) acc += x255;
    else if (vl == 0u) acc -= x255;
    return acc;
}

static uint32_t atom_bucket_from_u(const CauswtV8Atom *at, const Golay24Table *tbl) {
    uint32_t w24 = 0u;
    for (int k = 0; k < 24; ++k) {
        uint8_t idx = tbl->hdr.proj_idx[k];
        uint32_t bit = (uint32_t)((at->u_bits_256[idx >> 3] >> (idx & 7u)) & 1u);
        w24 |= (bit << k);
    }
    return hc_golay24_decode_lut_0mul(w24, tbl, NULL);
}

int hc_causwt8_bank_init(Causwt8Bank *bank, uint32_t cap_atoms, int32_t foss_gate_q12,
                         int32_t top_k_atoms, const uint8_t proj_idx[24]) {
    if (!bank || cap_atoms == 0u) return HC_ERR_ARG;
    memset(bank, 0, sizeof(*bank));
    bank->atoms = (CauswtV8Atom *)calloc(cap_atoms, sizeof(CauswtV8Atom));
    bank->descs = (Causwt24Desc *)calloc(cap_atoms, sizeof(Causwt24Desc));
    bank->csr_atoms = (uint32_t *)calloc(cap_atoms, sizeof(uint32_t));
    if (!bank->atoms || !bank->descs || !bank->csr_atoms) {
        hc_causwt8_bank_free(bank);
        return HC_ERR_NOMEM;
    }
    bank->cap_atoms = cap_atoms;
    bank->csr_cap = cap_atoms;

    memcpy(bank->hdr.magic, "CAUSWT8\0", 8);
    bank->hdr.vocab_size = HC_VOCAB_SIZE;
    bank->hdr.foss_gate_q12 = foss_gate_q12;
    bank->hdr.top_k_atoms = top_k_atoms > 0 ? top_k_atoms : 8;

    memcpy(bank->seg_hdr.magic, "CASEG2\n\0", 8);
    bank->seg_hdr.version = 2u;
    bank->seg_hdr.header_bytes = (uint16_t)sizeof(Caseg2Header);
    bank->seg_hdr.foss_gate_q12 = foss_gate_q12;
    bank->seg_hdr.top_k_atoms = bank->hdr.top_k_atoms;

    hc_golay24_init_table(&bank->golay, proj_idx);
    return HC_OK;
}

void hc_causwt8_bank_free(Causwt8Bank *bank) {
    if (!bank) return;
    free(bank->atoms);
    free(bank->descs);
    free(bank->csr_atoms);
    memset(bank, 0, sizeof(*bank));
}

int hc_causwt8_bank_add_atom(Causwt8Bank *bank, const CauswtV8Atom *atom,
                             const Causwt24Desc *desc_opt) {
    if (!bank || !atom) return HC_ERR_ARG;
    if (bank->n_atoms >= bank->cap_atoms) return HC_ERR_OVERFLOW;
    uint32_t id = bank->n_atoms++;
    bank->atoms[id] = *atom;
    if (desc_opt) {
        bank->descs[id] = *desc_opt;
    } else {
        Causwt24Desc *d = &bank->descs[id];
        memcpy(d->magic, "CAUSWT", 6);
        d->domain_id = atom->domain_id;
        d->view_mask = (uint8_t)(1u << (atom->view_class & 7u));
        d->atom_hash = atom->atom_hash;
        uint32_t bkt = atom_bucket_from_u(atom, &bank->golay);
        d->golay_cw24 = bank->golay.cw24_4096[bkt];
        d->g_scale_q12 = atom->g_scale_q12;
        d->u_scale_q12 = atom->u_scale_q12;
        d->sharp_q8 = atom->sharp_q8;
        d->flags = 1u;
    }
    bank->hdr.n_atoms = bank->n_atoms;
    bank->seg_hdr.n_atoms = (uint16_t)bank->n_atoms;
    return HC_OK;
}

int hc_causwt8_bank_build_csr(Causwt8Bank *bank) {
    if (!bank) return HC_ERR_ARG;
    uint32_t counts[HC_GOLAY_BUCKETS];
    memset(counts, 0, sizeof(counts));
    for (uint32_t a = 0u; a < bank->n_atoms; ++a) {
        uint32_t bkt = atom_bucket_from_u(&bank->atoms[a], &bank->golay);
        bank->descs[a].golay_cw24 = bank->golay.cw24_4096[bkt];
        counts[bkt]++;
    }
    uint32_t acc = 0u;
    for (uint32_t b = 0u; b < HC_GOLAY_BUCKETS; ++b) {
        bank->csr_offsets[b] = acc;
        acc += counts[b];
    }
    bank->csr_offsets[HC_GOLAY_BUCKETS] = acc;

    uint32_t cursor[HC_GOLAY_BUCKETS];
    memcpy(cursor, bank->csr_offsets, sizeof(cursor));
    for (uint32_t a = 0u; a < bank->n_atoms; ++a) {
        uint32_t bkt = (bank->descs[a].golay_cw24 >> 12) & 0xFFFu;
        bank->csr_atoms[cursor[bkt]++] = a;
    }
    bank->golay.hdr.n_atoms = bank->n_atoms;
    bank->hdr.body_crc32 = hc_crc32_ieee((const uint8_t *)bank->atoms,
                                         (size_t)bank->n_atoms * sizeof(CauswtV8Atom));
    return HC_OK;
}

int hc_causwt8_serialize_caseg2(const Causwt8Bank *bank, uint8_t *out_buf,
                                size_t out_cap, size_t *out_len) {
    if (!bank || !out_buf || !out_len) return HC_ERR_ARG;
    size_t body_bytes = sizeof(CauswtV8Header) +
                        (size_t)bank->n_atoms * sizeof(Causwt24Desc) +
                        (size_t)bank->n_atoms * sizeof(CauswtV8Atom);
    size_t total = sizeof(Caseg2Header) + body_bytes;
    if (total > out_cap) return HC_ERR_OVERFLOW;

    uint8_t *body = out_buf + sizeof(Caseg2Header);
    size_t pos = 0u;
    memcpy(body + pos, &bank->hdr, sizeof(CauswtV8Header));
    pos += sizeof(CauswtV8Header);
    if (bank->n_atoms > 0u) {
        size_t db = (size_t)bank->n_atoms * sizeof(Causwt24Desc);
        size_t ab = (size_t)bank->n_atoms * sizeof(CauswtV8Atom);
        memcpy(body + pos, bank->descs, db);
        pos += db;
        memcpy(body + pos, bank->atoms, ab);
        pos += ab;
    }

    Caseg2Header sh = bank->seg_hdr;
    sh.n_atoms = (uint16_t)bank->n_atoms;
    sh.body_len = (uint32_t)body_bytes;
    sh.body_crc32 = hc_crc32_ieee(body, body_bytes);
    hc_sha256(body, body_bytes, sh.body_sha256);
    memcpy(out_buf, &sh, sizeof(Caseg2Header));
    *out_len = total;
    return HC_OK;
}

int hc_causwt8_verify_caseg2(const uint8_t *buf, size_t len, Caseg2Header *out_hdr) {
    if (!buf || len < sizeof(Caseg2Header) + sizeof(CauswtV8Header)) return HC_ERR_FMT;
    Caseg2Header sh;
    memcpy(&sh, buf, sizeof(Caseg2Header));
    if (memcmp(sh.magic, "CASEG2\n\0", 8) != 0 || sh.header_bytes != sizeof(Caseg2Header)) {
        return HC_ERR_FMT;
    }
    if (sizeof(Caseg2Header) + (size_t)sh.body_len != len) return HC_ERR_FMT;
    const uint8_t *body = buf + sizeof(Caseg2Header);
    if (hc_crc32_ieee(body, sh.body_len) != sh.body_crc32) return HC_ERR_CRC;
    uint8_t sha[32];
    hc_sha256(body, sh.body_len, sha);
    if (memcmp(sha, sh.body_sha256, 32) != 0) return HC_ERR_SHA;
    if (out_hdr) *out_hdr = sh;
    return HC_OK;
}

static void eval_atom_candidate(
    uint32_t a, const CauswtV8Atom *at, const int32_t u_nib_lut[64][16],
    const int64_t xw[256], int32_t g_trit_lut[51][256], int *g_lut_built,
    int64_t x255, int64_t gate_thr, int top_k,
    int64_t best_sc[32], int32_t best_id[32], uint32_t *eval_cnt
) {
    (*eval_cnt)++;
    int64_t u_q12 = (dot_bits256_nib_i64(at->u_bits_256, u_nib_lut) * (int64_t)at->u_scale_q12) >> 12;
    if (u_q12 <= 1024LL) return;

    if (!(*g_lut_built)) {
        build_g_trit_lut(xw, g_trit_lut);
        *g_lut_built = 1;
    }
    int64_t g_q12 = (dot_trit256_lut_i64(at->g_trit_256, g_trit_lut, x255) * (int64_t)at->g_scale_q12) >> 12;
    if (g_q12 <= gate_thr) return;

    int64_t excess = g_q12 - gate_thr;
    int64_t e2 = (excess * excess) >> 10;
    int64_t u2 = (u_q12 * u_q12) >> 12;
    int64_t sc = (((e2 * excess) >> 10) * u2) >> 12;
    if (sc <= 0) sc = 1;

    if (sc > best_sc[top_k - 1]) {
        int pos = top_k - 1;
        while (pos > 0 && sc > best_sc[pos - 1]) {
            best_sc[pos] = best_sc[pos - 1];
            best_id[pos] = best_id[pos - 1];
            --pos;
        }
        best_sc[pos] = sc;
        best_id[pos] = (int32_t)a;
    }
}

int hc_causwt8_exec_routed(const Causwt8Bank *bank, const int32_t q_fast_slow_q12[256],
                           const int32_t q_topic_q12[256], uint32_t list_k,
                           int32_t out_delta_q8[HC_VOCAB_SIZE], CauswtExecStats *out_stats) {
    if (!bank || !q_fast_slow_q12 || !q_topic_q12 || !out_delta_q8) return HC_ERR_ARG;
    for (uint32_t v = 0u; v < HC_VOCAB_SIZE; ++v) out_delta_q8[v] = 0;

    int64_t xw[256], uw[256];
    for (int i = 0; i < 256; ++i) {
        xw[i] = (int64_t)q_fast_slow_q12[i];
        uw[i] = (int64_t)q_topic_q12[i];
    }
    hc_fwht256_i64(xw);
    hc_fwht256_i64(uw);
    for (int i = 0; i < 256; ++i) {
        xw[i] >>= 4;
        uw[i] >>= 4;
    }

    int32_t u_nib_lut[64][16];
    build_u_nib_lut(uw, u_nib_lut);
    int32_t g_trit_lut[51][256];
    int g_lut_built = 0;
    const int64_t x255 = xw[255];

    int top_k = bank->hdr.top_k_atoms;
    if (top_k <= 0) top_k = 8;
    if (top_k > 32) top_k = 32;
    int64_t best_sc[32];
    int32_t best_id[32];
    for (int k = 0; k < top_k; ++k) { best_sc[k] = 0; best_id[k] = -1; }

    uint32_t w24 = 0u;
    for (int k = 0; k < 24; ++k) {
        if (uw[bank->golay.hdr.proj_idx[k]] >= 0) w24 |= (1u << k);
    }
    int32_t err_wt = 0;
    uint32_t b0 = hc_golay24_decode_lut_0mul(w24, &bank->golay, &err_wt);

    uint32_t eval_cnt = 0u;
    uint32_t buckets_scanned = 0u;

    if (list_k <= 1u) {
        uint32_t sp = bank->csr_offsets[b0];
        uint32_t ep = bank->csr_offsets[b0 + 1u];
        buckets_scanned = 1u;
        for (uint32_t p = sp; p < ep; ++p) {
            uint32_t a = bank->csr_atoms[p];
            eval_atom_candidate(a, &bank->atoms[a], u_nib_lut, xw, g_trit_lut,
                                &g_lut_built, x255, (int64_t)bank->hdr.foss_gate_q12,
                                top_k, best_sc, best_id, &eval_cnt);
        }
    } else {
        uint64_t occ_bits[64];
        memset(occ_bits, 0, sizeof(occ_bits));
        for (uint32_t b = 0u; b < HC_GOLAY_BUCKETS; ++b) {
            if (bank->csr_offsets[b + 1u] > bank->csr_offsets[b]) {
                occ_bits[b >> 6] |= (1ULL << (b & 63u));
            }
        }
        uint16_t top_b[HC_SOFTLIST_MAX];
        uint32_t n_b = hc_golay24_softlist64(uw, &bank->golay, occ_bits, list_k, top_b);
        buckets_scanned = n_b;
        for (uint32_t j = 0u; j < n_b; ++j) {
            uint32_t b = (uint32_t)top_b[j];
            uint32_t sp = bank->csr_offsets[b];
            uint32_t ep = bank->csr_offsets[b + 1u];
            for (uint32_t p = sp; p < ep; ++p) {
                uint32_t a = bank->csr_atoms[p];
                eval_atom_candidate(a, &bank->atoms[a], u_nib_lut, xw, g_trit_lut,
                                    &g_lut_built, x255, (int64_t)bank->hdr.foss_gate_q12,
                                    top_k, best_sc, best_id, &eval_cnt);
            }
        }
    }

    uint32_t fired = 0u;
    int64_t w_sum = 0;
    for (int k = 0; k < top_k; ++k) {
        if (best_id[k] >= 0 && best_sc[k] > 0) {
            fired++;
            w_sum += best_sc[k];
        }
    }
    if (fired > 0u && w_sum > 0) {
        for (int k = 0; k < top_k; ++k) {
            int32_t aid = best_id[k];
            if (aid < 0 || best_sc[k] <= 0) continue;
            const CauswtV8Atom *at = &bank->atoms[aid];
            int64_t w_q8 = (best_sc[k] * (int64_t)at->sharp_q8) / w_sum;
            for (int j = 0; j < 16; ++j) {
                uint16_t tid = at->tok_ids[j];
                int16_t lg = at->tok_lg_q8[j];
                if (tid < bank->hdr.vocab_size && lg != 0) {
                    out_delta_q8[tid] += (int32_t)((w_q8 * (int64_t)lg) >> 8);
                }
            }
        }
    }

    if (out_stats) {
        memset(out_stats, 0, sizeof(*out_stats));
        out_stats->fired = fired;
        out_stats->top_score = (fired > 0u)
            ? (int32_t)(best_sc[0] > 2147483647LL ? 2147483647LL : best_sc[0]) : 0;
        out_stats->top_domain = (fired > 0u) ? (int32_t)bank->atoms[best_id[0]].domain_id : -1;
        out_stats->top_view_class = (fired > 0u) ? (int32_t)bank->atoms[best_id[0]].view_class : -1;
        out_stats->buckets_scanned = buckets_scanned;
        out_stats->atoms_evaluated = eval_cnt;
        out_stats->decoded_bucket = b0;
        out_stats->decoded_err_weight = err_wt;
    }
    return HC_OK;
}
