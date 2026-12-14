/*
 * common.c — Zero-FP Integer Primitives, SHA-256, CRC-32, FWHT, and 3^5 Trit Packing
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#define _POSIX_C_SOURCE 199309L
#include "hypercodec_qvec_abi.h"

#include <string.h>
#include <time.h>

uint64_t hc_now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

uint32_t hc_crc32_ieee(const uint8_t *data, size_t len) {
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) {
        crc ^= (uint32_t)data[i];
        for (int b = 0; b < 8; ++b) {
            uint32_t mask = (uint32_t)(-(int32_t)(crc & 1u));
            crc = (crc >> 1) ^ (0xEDB88320u & mask);
        }
    }
    return ~crc;
}

uint64_t hc_splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

/* Pure FIPS 180-4 SHA-256 over general-purpose 32-bit integer registers */
static inline uint32_t rotr32(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
}

static void sha256_compress(uint32_t state[8], const uint8_t block[64]) {
    static const uint32_t K[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
        0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
        0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
        0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
        0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
        0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
        0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
        0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
        0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
        0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
        0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
        0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
        0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
        0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
        0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
        0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
    };
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
        int j = i << 2;
        w[i] = ((uint32_t)block[j] << 24) |
               ((uint32_t)block[j + 1] << 16) |
               ((uint32_t)block[j + 2] << 8) |
               (uint32_t)block[j + 3];
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t s0 = rotr32(w[i - 15], 7u) ^ rotr32(w[i - 15], 18u) ^ (w[i - 15] >> 3);
        uint32_t s1 = rotr32(w[i - 2], 17u) ^ rotr32(w[i - 2], 19u) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }

    uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
    uint32_t e = state[4], f = state[5], g = state[6], h = state[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t S1 = rotr32(e, 6u) ^ rotr32(e, 11u) ^ rotr32(e, 25u);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + K[i] + w[i];
        uint32_t S0 = rotr32(a, 2u) ^ rotr32(a, 13u) ^ rotr32(a, 22u);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    state[0] += a; state[1] += b; state[2] += c; state[3] += d;
    state[4] += e; state[5] += f; state[6] += g; state[7] += h;
}

void hc_sha256(const uint8_t *msg, size_t len, uint8_t out[32]) {
    uint32_t state[8] = {
        0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
        0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
    };
    size_t pos = 0;
    while (pos + 64u <= len) {
        sha256_compress(state, msg + pos);
        pos += 64u;
    }
    uint8_t tail[128];
    memset(tail, 0, sizeof(tail));
    size_t rem = len - pos;
    if (rem > 0u) memcpy(tail, msg + pos, rem);
    tail[rem] = 0x80u;
    size_t total_blocks = (rem + 9u <= 64u) ? 64u : 128u;
    uint64_t bit_len = (uint64_t)len << 3;
    for (int i = 0; i < 8; ++i) {
        tail[total_blocks - 1u - (size_t)i] = (uint8_t)(bit_len >> (i << 3));
    }
    sha256_compress(state, tail);
    if (total_blocks == 128u) sha256_compress(state, tail + 64);

    for (int i = 0; i < 8; ++i) {
        int j = i << 2;
        out[j]     = (uint8_t)(state[i] >> 24);
        out[j + 1] = (uint8_t)(state[i] >> 16);
        out[j + 2] = (uint8_t)(state[i] >> 8);
        out[j + 3] = (uint8_t)(state[i]);
    }
}

void hc_fwht64_i64(int64_t v[64]) {
    for (int h = 1; h < 64; h <<= 1) {
        int step = h << 1;
        for (int i = 0; i < 64; i += step) {
            for (int j = i; j < i + h; ++j) {
                int64_t a = v[j];
                int64_t b = v[j + h];
                v[j]     = a + b;
                v[j + h] = a - b;
            }
        }
    }
}

void hc_fwht256_i64(int64_t v[256]) {
    for (int h = 1; h < 256; h <<= 1) {
        int step = h << 1;
        for (int i = 0; i < 256; i += step) {
            for (int j = i; j < i + h; ++j) {
                int64_t a = v[j];
                int64_t b = v[j + h];
                v[j]     = a + b;
                v[j + h] = a - b;
            }
        }
    }
}

void hc_pack_trit256(const int8_t trits_256[256], uint8_t out_52b[52]) {
    for (int b = 0; b < 51; ++b) {
        int base = b * 5;
        uint32_t v = 0u, mult = 1u;
        for (int k = 0; k < 5; ++k) {
            int t = (int)trits_256[base + k];
            uint32_t d = (t < 0) ? 0u : ((t == 0) ? 1u : 2u);
            v += d * mult;
            mult *= 3u;
        }
        out_52b[b] = (uint8_t)v;
    }
    int t255 = (int)trits_256[255];
    out_52b[51] = (uint8_t)((t255 < 0) ? 0u : ((t255 == 0) ? 1u : 2u));
}

void hc_unpack_trit256(const uint8_t in_52b[52], int8_t out_256[256]) {
    for (int b = 0; b < 51; ++b) {
        uint32_t v = (uint32_t)in_52b[b];
        int base = b * 5;
        for (int k = 0; k < 5; ++k) {
            uint32_t d = v % 3u;
            v /= 3u;
            out_256[base + k] = (d == 0u) ? (int8_t)-1 : ((d == 1u) ? (int8_t)0 : (int8_t)1);
        }
    }
    uint32_t d255 = (uint32_t)in_52b[51] % 3u;
    out_256[255] = (d255 == 0u) ? (int8_t)-1 : ((d255 == 1u) ? (int8_t)0 : (int8_t)1);
}
