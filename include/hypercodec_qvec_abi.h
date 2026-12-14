/*
 * hypercodec_qvec_abi.h — Zero-FP Binary ABI Contract for hypercodec-qvec
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#ifndef WIRKUNG_HYPERCODEC_QVEC_ABI_H
#define WIRKUNG_HYPERCODEC_QVEC_ABI_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#define HC_STATIC_ASSERT(cond, msg) static_assert((cond), msg)
#define HC_ALIGNAS(n) alignas(n)
#else
#include <assert.h>
#define HC_STATIC_ASSERT(cond, msg) _Static_assert((cond), msg)
#define HC_ALIGNAS(n) __attribute__((aligned(n)))
#endif

/* Status codes */
#define HC_OK            0
#define HC_ERR_ARG      -1
#define HC_ERR_FMT      -2
#define HC_ERR_CRC      -3
#define HC_ERR_SHA      -4
#define HC_ERR_CHAIN    -5
#define HC_ERR_OVERFLOW -6
#define HC_ERR_NOMEM    -7
#define HC_ERR_UNCORR   -8

/* Fixed-point & codec dimensions */
#define HC_VOCAB_SIZE       4096u
#define HC_VIEW_DIM         256u
#define HC_KERR_MODES       64u
#define HC_GOLAY_BUCKETS    4096u
#define HC_SOFTLIST_MAX     64u

#define HC_Q12_SHIFT        12u
#define HC_Q12_ONE          4096
#define HC_Q12_CLIP         4096
#define HC_Q24_SHIFT        24u

/* Species S1: CAUSWT (24 B) compact 8-view causal weight descriptor */
typedef struct __attribute__((packed)) Causwt24Desc {
    uint8_t  magic[6];      /* "CAUSWT" */
    uint8_t  domain_id;
    uint8_t  view_mask;     /* 8-view active bitmask */
    uint32_t atom_hash;
    uint32_t golay_cw24;    /* [24,12,8] codeword in low 24 bits */
    int16_t  g_scale_q12;
    int16_t  u_scale_q12;
    int16_t  sharp_q8;
    uint16_t flags;
} Causwt24Desc;

HC_STATIC_ASSERT(sizeof(Causwt24Desc) == 24u, "Causwt24Desc is 24 B");

/* Species S1: CASEG2 (64 B) cache-line segment header */
typedef struct HC_ALIGNAS(64) Caseg2Header {
    uint8_t  magic[8];      /* "CASEG2\n\0" */
    uint16_t version;
    uint16_t header_bytes;  /* 64 */
    uint16_t n_atoms;
    uint16_t flags;
    uint32_t body_len;
    uint32_t body_crc32;
    int32_t  foss_gate_q12;
    int32_t  top_k_atoms;
    uint8_t  body_sha256[32];
} Caseg2Header;

HC_STATIC_ASSERT(sizeof(Caseg2Header) == 64u, "Caseg2Header is 64 B cache line");

/* Species S1: CAUSWT8 (32 B) header and 160 B 8-view causal weight atom */
typedef struct __attribute__((packed)) CauswtV8Header {
    uint8_t  magic[8];      /* "CAUSWT8\0" */
    uint32_t n_atoms;
    uint32_t vocab_size;    /* 4096 */
    int32_t  foss_gate_q12;
    int32_t  top_k_atoms;
    uint32_t body_crc32;
    uint32_t reserved;
} CauswtV8Header;

HC_STATIC_ASSERT(sizeof(CauswtV8Header) == 32u, "CauswtV8Header is 32 B");

typedef struct __attribute__((packed)) CauswtV8Atom {
    uint8_t  domain_id;
    uint8_t  view_class;    /* 0..7 */
    int16_t  g_scale_q12;
    int16_t  u_scale_q12;
    int16_t  sharp_q8;
    uint32_t atom_hash;
    uint8_t  g_trit_256[52]; /* 256 trits packed 3^5 per byte (51*5 + 1) */
    uint8_t  u_bits_256[32]; /* 256-bit Walsh topic gate */
    uint16_t tok_ids[16];
    int16_t  tok_lg_q8[16];
} CauswtV8Atom;

HC_STATIC_ASSERT(sizeof(CauswtV8Atom) == 160u, "CauswtV8Atom is 160 B");

/* Species S1: GOLAY24I (40 B) CSR bucket directory header */
typedef struct __attribute__((packed)) Golay24IdxHeader {
    uint8_t  magic[8];      /* "GOLAY24I" */
    uint32_t n_atoms;
    uint32_t n_buckets;     /* 4096 */
    uint8_t  proj_idx[24];
} Golay24IdxHeader;

HC_STATIC_ASSERT(sizeof(Golay24IdxHeader) == 40u, "Golay24IdxHeader is 40 B");

/* Species S3: MRAILv4 frame kinds */
#define HC_MRAIL_K_TRACK   1u
#define HC_MRAIL_K_ANCHOR  2u
#define HC_MRAIL_K_DELTA   3u

/* Species S3: MrailV4Header (64 B aligned) */
typedef struct HC_ALIGNAS(64) MrailV4Header {
    uint8_t  magic[8];          /* "MRAIL\x04\x00\x00" */
    uint32_t version;           /* 4 */
    uint32_t anchor_stride;
    uint32_t n_entries;
    uint32_t committed_count;
    uint32_t latest_anchor_idx;
    uint32_t flags;
    uint8_t  chain_head_sha256[32];
} MrailV4Header;

HC_STATIC_ASSERT(sizeof(MrailV4Header) == 64u, "MrailV4Header is 64 B");

/* Species S3: MrailV4Entry (128 B = 96 B authenticated body + 32 B chain SHA-256) */
typedef struct HC_ALIGNAS(64) MrailV4Entry {
    uint32_t seq;
    uint16_t kind;              /* HC_MRAIL_K_TRACK / K_ANCHOR / K_DELTA */
    uint16_t n_deltas;          /* active sparse lane count (0..6) or anchor slot */
    uint32_t anchor_ref;        /* base anchor seq */
    uint32_t payload_crc32;
    uint8_t  ctx_tag[16];       /* prefix-riding context hash prefix */
    uint16_t delta_idx[8];      /* sparse lane indices in 0..63 */
    int64_t  delta_val[6];      /* sparse int64 lane deltas */
    uint8_t  chain_sha256[32];  /* SHA256(body[0..95] || tag_sha[32] || prev[32]) */
} MrailV4Entry;

HC_STATIC_ASSERT(sizeof(MrailV4Entry) == 128u, "MrailV4Entry is 128 B");
HC_STATIC_ASSERT(offsetof(MrailV4Entry, chain_sha256) == 96u, "chain_sha256 at offset 96");

/* Species S3: PRSM01 serialized container header (64 B aligned) */
typedef struct HC_ALIGNAS(64) Prsm01Header {
    uint8_t  magic[8];          /* "PRSM01\0\0" */
    uint32_t version;           /* 1 */
    uint32_t n_anchors;
    uint32_t n_entries;
    uint32_t anchor_stride;
    uint32_t body_crc32;
    uint32_t flags;
    uint8_t  body_sha256[32];
} Prsm01Header;

HC_STATIC_ASSERT(sizeof(Prsm01Header) == 64u, "Prsm01Header is 64 B");

/* Pure SWAR 0-MUL population counts */
static inline uint32_t hc_popcnt32_0mul(uint32_t x) {
    x -= (x >> 1) & 0x55555555u;
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0F0F0F0Fu;
    x += x >> 8;
    x += x >> 16;
    return x & 0x3Fu;
}

static inline uint32_t hc_popcnt64_0mul(uint64_t x) {
    x -= (x >> 1) & 0x5555555555555555ULL;
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    x += x >> 8;
    x += x >> 16;
    x += x >> 32;
    return (uint32_t)(x & 0x7Fu);
}

/* Common integer primitives */
uint64_t hc_now_ns(void);
uint32_t hc_crc32_ieee(const uint8_t *data, size_t len);
void     hc_sha256(const uint8_t *msg, size_t len, uint8_t out[32]);
uint64_t hc_splitmix64(uint64_t x);
void     hc_fwht64_i64(int64_t v[64]);
void     hc_fwht256_i64(int64_t v[256]);
void     hc_pack_trit256(const int8_t trits_256[256], uint8_t out_52b[52]);
void     hc_unpack_trit256(const uint8_t in_52b[52], int8_t out_256[256]);

#ifdef __cplusplus
}
#endif

#endif /* WIRKUNG_HYPERCODEC_QVEC_ABI_H */
