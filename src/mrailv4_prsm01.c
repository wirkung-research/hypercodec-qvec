/*
 * mrailv4_prsm01.c — Species S3: MRAILv4 Prefix-Riding Hash Chain + PRSM01 O(1) Replay Codec
 * Owner & Author: David Tom Foss / Wirkung Inc. (david@wirku.ng)
 * License: PolyForm-Noncommercial-1.0.0
 */
#include "hypercodec_qvec.h"

#include <stdlib.h>
#include <string.h>

static void mrail_domain_tag_sha(uint8_t out[32]) {
    static const char dom[] = "HC-MRAILV4-PRSM01-1";
    hc_sha256((const uint8_t *)dom, 19u, out);
}

static void prsm01_refresh_sha(Prsm01State *st) {
    uint8_t buf[sizeof(st->lanes) + sizeof(st->step) + sizeof(st->domain_id) + sizeof(st->flags)];
    size_t pos = 0u;
    memcpy(buf + pos, st->lanes, sizeof(st->lanes));
    pos += sizeof(st->lanes);
    memcpy(buf + pos, &st->step, sizeof(st->step));
    pos += sizeof(st->step);
    memcpy(buf + pos, &st->domain_id, sizeof(st->domain_id));
    pos += sizeof(st->domain_id);
    memcpy(buf + pos, &st->flags, sizeof(st->flags));
    pos += sizeof(st->flags);
    hc_sha256(buf, pos, st->state_sha256);
}

void hc_mrail_ctx_hash(const char *tag, uint64_t seq, const uint8_t *payload,
                       size_t len, uint8_t out_tag16[16]) {
    uint8_t buf[256];
    size_t tlen = tag ? strlen(tag) : 0u;
    if (tlen > 64u) tlen = 64u;
    size_t pos = 0u;
    if (tlen > 0u) {
        memcpy(buf + pos, tag, tlen);
        pos += tlen;
    }
    memcpy(buf + pos, &seq, sizeof(seq));
    pos += sizeof(seq);
    size_t plen = (payload && len > 0u) ? (len > 160u ? 160u : len) : 0u;
    if (plen > 0u) {
        memcpy(buf + pos, payload, plen);
        pos += plen;
    }
    uint8_t sha[32];
    hc_sha256(buf, pos, sha);
    memcpy(out_tag16, sha, 16u);
}

static void mrailv4_seal_entry(MrailV4Rail *rail, MrailV4Entry *ent) {
    uint8_t chain_buf[160];
    memcpy(chain_buf, ent, 96u);
    mrail_domain_tag_sha(chain_buf + 96u);
    if (rail->hdr.n_entries == 0u) {
        memset(chain_buf + 128u, 0, 32u);
    } else {
        memcpy(chain_buf + 128u, rail->hdr.chain_head_sha256, 32u);
    }
    hc_sha256(chain_buf, 160u, ent->chain_sha256);
    memcpy(rail->hdr.chain_head_sha256, ent->chain_sha256, 32u);
    rail->hdr.n_entries++;
    rail->hdr.committed_count++;
}

static int mrailv4_ensure_anchor_cap(MrailV4Rail *rail, uint32_t need) {
    if (need <= rail->cap_anchors) return HC_OK;
    uint32_t ncap = rail->cap_anchors ? rail->cap_anchors * 2u : 32u;
    while (ncap < need) ncap *= 2u;
    Prsm01State *na = (Prsm01State *)realloc(rail->anchors, (size_t)ncap * sizeof(Prsm01State));
    if (!na) return HC_ERR_NOMEM;
    rail->anchors = na;
    rail->cap_anchors = ncap;
    return HC_OK;
}

static int mrailv4_emit_anchor(MrailV4Rail *rail, const char *label) {
    if (rail->hdr.n_entries >= rail->cap_entries) return HC_ERR_OVERFLOW;
    int rc = mrailv4_ensure_anchor_cap(rail, rail->n_anchors + 1u);
    if (rc != HC_OK) return rc;

    prsm01_refresh_sha(&rail->live_state);
    uint32_t slot = rail->n_anchors++;
    rail->anchors[slot] = rail->live_state;

    MrailV4Entry *ent = &rail->entries[rail->hdr.n_entries];
    memset(ent, 0, sizeof(*ent));
    ent->seq = rail->hdr.n_entries;
    ent->kind = HC_MRAIL_K_ANCHOR;
    ent->n_deltas = (uint16_t)slot;
    ent->anchor_ref = ent->seq;
    ent->payload_crc32 = hc_crc32_ieee((const uint8_t *)&rail->anchors[slot], sizeof(Prsm01State));
    hc_mrail_ctx_hash(label ? label : "K_ANCHOR", ent->seq,
                      rail->anchors[slot].state_sha256, 32u, ent->ctx_tag);
    rail->hdr.latest_anchor_idx = slot;
    mrailv4_seal_entry(rail, ent);
    return HC_OK;
}

int hc_mrailv4_init(MrailV4Rail *rail, uint32_t anchor_stride,
                    uint32_t cap_entries, uint32_t domain_id) {
    if (!rail || anchor_stride == 0u || cap_entries < 2u) return HC_ERR_ARG;
    memset(rail, 0, sizeof(*rail));
    rail->entries = (MrailV4Entry *)calloc(cap_entries, sizeof(MrailV4Entry));
    rail->cap_anchors = (cap_entries / anchor_stride) + 8u;
    rail->anchors = (Prsm01State *)calloc(rail->cap_anchors, sizeof(Prsm01State));
    if (!rail->entries || !rail->anchors) {
        hc_mrailv4_free(rail);
        return HC_ERR_NOMEM;
    }
    rail->cap_entries = cap_entries;
    memcpy(rail->hdr.magic, "MRAIL\x04\x00\x00", 8);
    rail->hdr.version = 4u;
    rail->hdr.anchor_stride = anchor_stride;
    rail->live_state.domain_id = domain_id;
    prsm01_refresh_sha(&rail->live_state);

    return mrailv4_emit_anchor(rail, "ANCHOR_BOOT");
}

void hc_mrailv4_free(MrailV4Rail *rail) {
    if (!rail) return;
    free(rail->entries);
    free(rail->anchors);
    memset(rail, 0, sizeof(*rail));
}

int hc_mrailv4_append_track(MrailV4Rail *rail, const char *ctx_label,
                            const uint8_t *ctx_data, size_t ctx_len) {
    if (!rail) return HC_ERR_ARG;
    if (rail->hdr.n_entries >= rail->cap_entries) return HC_ERR_OVERFLOW;

    MrailV4Entry *ent = &rail->entries[rail->hdr.n_entries];
    memset(ent, 0, sizeof(*ent));
    ent->seq = rail->hdr.n_entries;
    ent->kind = HC_MRAIL_K_TRACK;
    ent->anchor_ref = rail->hdr.latest_anchor_idx;
    ent->payload_crc32 = (ctx_data && ctx_len > 0u) ? hc_crc32_ieee(ctx_data, ctx_len) : 0u;
    hc_mrail_ctx_hash(ctx_label ? ctx_label : "K_TRACK", ent->seq, ctx_data, ctx_len, ent->ctx_tag);
    mrailv4_seal_entry(rail, ent);
    return HC_OK;
}

int hc_mrailv4_append_delta(MrailV4Rail *rail, uint16_t n_deltas,
                            const uint16_t *lane_idx, const int64_t *lane_delta) {
    if (!rail || n_deltas > 6u) return HC_ERR_ARG;
    if (n_deltas > 0u && (!lane_idx || !lane_delta)) return HC_ERR_ARG;
    if (rail->hdr.n_entries + 2u > rail->cap_entries) return HC_ERR_OVERFLOW;

    MrailV4Entry *ent = &rail->entries[rail->hdr.n_entries];
    memset(ent, 0, sizeof(*ent));
    ent->seq = rail->hdr.n_entries;
    ent->kind = HC_MRAIL_K_DELTA;
    ent->n_deltas = n_deltas;
    ent->anchor_ref = rail->hdr.latest_anchor_idx;

    for (uint16_t k = 0u; k < n_deltas; ++k) {
        if (lane_idx[k] >= HC_KERR_MODES) return HC_ERR_ARG;
        ent->delta_idx[k] = lane_idx[k];
        ent->delta_val[k] = lane_delta[k];
        rail->live_state.lanes[lane_idx[k]] += lane_delta[k];
    }
    rail->live_state.step++;
    prsm01_refresh_sha(&rail->live_state);

    ent->payload_crc32 = hc_crc32_ieee((const uint8_t *)ent->delta_val,
                                       sizeof(ent->delta_val));
    hc_mrail_ctx_hash("K_DELTA", ent->seq, rail->live_state.state_sha256, 32u, ent->ctx_tag);
    mrailv4_seal_entry(rail, ent);

    if ((rail->live_state.step % rail->hdr.anchor_stride) == 0u) {
        return mrailv4_emit_anchor(rail, "K_ANCHOR_STRIDE");
    }
    return HC_OK;
}

int hc_mrailv4_verify_chain(const MrailV4Rail *rail, uint32_t *out_bad_idx) {
    if (!rail || memcmp(rail->hdr.magic, "MRAIL\x04\x00\x00", 8) != 0) return HC_ERR_FMT;
    uint8_t prev[32];
    memset(prev, 0, sizeof(prev));
    uint8_t chain_buf[160];
    mrail_domain_tag_sha(chain_buf + 96u);

    for (uint32_t i = 0u; i < rail->hdr.n_entries; ++i) {
        const MrailV4Entry *ent = &rail->entries[i];
        if (ent->seq != i) {
            if (out_bad_idx) *out_bad_idx = i;
            return HC_ERR_CHAIN;
        }
        memcpy(chain_buf, ent, 96u);
        memcpy(chain_buf + 128u, prev, 32u);
        uint8_t expected[32];
        hc_sha256(chain_buf, 160u, expected);
        if (memcmp(expected, ent->chain_sha256, 32u) != 0) {
            if (out_bad_idx) *out_bad_idx = i;
            return HC_ERR_CHAIN;
        }
        if (ent->kind == HC_MRAIL_K_ANCHOR) {
            uint32_t slot = ent->n_deltas;
            if (slot >= rail->n_anchors) {
                if (out_bad_idx) *out_bad_idx = i;
                return HC_ERR_FMT;
            }
            uint32_t acrc = hc_crc32_ieee((const uint8_t *)&rail->anchors[slot], sizeof(Prsm01State));
            if (acrc != ent->payload_crc32) {
                if (out_bad_idx) *out_bad_idx = i;
                return HC_ERR_CRC;
            }
        }
        memcpy(prev, ent->chain_sha256, 32u);
    }
    if (rail->hdr.n_entries > 0u &&
        memcmp(prev, rail->hdr.chain_head_sha256, 32u) != 0) {
        if (out_bad_idx) *out_bad_idx = rail->hdr.n_entries - 1u;
        return HC_ERR_CHAIN;
    }
    return HC_OK;
}

static void apply_delta_entry(Prsm01State *st, const MrailV4Entry *ent) {
    for (uint16_t k = 0u; k < ent->n_deltas; ++k) {
        st->lanes[ent->delta_idx[k]] += ent->delta_val[k];
    }
    st->step++;
}

int hc_mrailv4_replay_full(const MrailV4Rail *rail, uint32_t target_seq,
                           Prsm01State *out_state, uint32_t *out_steps) {
    if (!rail || !out_state || target_seq >= rail->hdr.n_entries) return HC_ERR_ARG;
    memset(out_state, 0, sizeof(*out_state));
    out_state->domain_id = rail->live_state.domain_id;
    uint32_t steps = 0u;
    for (uint32_t i = 0u; i <= target_seq; ++i) {
        const MrailV4Entry *ent = &rail->entries[i];
        if (ent->kind == HC_MRAIL_K_DELTA) {
            apply_delta_entry(out_state, ent);
        }
        steps++;
    }
    prsm01_refresh_sha(out_state);
    if (out_steps) *out_steps = steps;
    return HC_OK;
}

int hc_mrailv4_replay_o1(const MrailV4Rail *rail, uint32_t target_seq,
                         Prsm01State *out_state, uint32_t *out_steps) {
    if (!rail || !out_state || target_seq >= rail->hdr.n_entries) return HC_ERR_ARG;
    const MrailV4Entry *t_ent = &rail->entries[target_seq];
    uint32_t a_slot = (t_ent->kind == HC_MRAIL_K_ANCHOR) ? (uint32_t)t_ent->n_deltas : t_ent->anchor_ref;
    if (a_slot >= rail->n_anchors) return HC_ERR_FMT;

    /* Locate the K_ANCHOR entry for a_slot (bounded backward walk <= anchor_stride + 2) */
    uint32_t start_seq = target_seq;
    while (start_seq > 0u) {
        const MrailV4Entry *e = &rail->entries[start_seq];
        if (e->kind == HC_MRAIL_K_ANCHOR && e->n_deltas == a_slot) break;
        start_seq--;
    }
    *out_state = rail->anchors[a_slot];
    uint32_t steps = 1u;
    for (uint32_t i = start_seq + 1u; i <= target_seq; ++i) {
        const MrailV4Entry *ent = &rail->entries[i];
        if (ent->kind == HC_MRAIL_K_DELTA) {
            apply_delta_entry(out_state, ent);
        }
        steps++;
    }
    prsm01_refresh_sha(out_state);
    if (out_steps) *out_steps = steps;
    return HC_OK;
}

int hc_prsm01_serialize(const MrailV4Rail *rail, uint8_t *out_buf,
                        size_t cap, size_t *out_len) {
    if (!rail || !out_buf || !out_len) return HC_ERR_ARG;
    size_t anchor_bytes = (size_t)rail->n_anchors * sizeof(Prsm01State);
    size_t entry_bytes = (size_t)rail->hdr.n_entries * sizeof(MrailV4Entry);
    size_t body_bytes = sizeof(MrailV4Header) + anchor_bytes + entry_bytes;
    size_t total = sizeof(Prsm01Header) + body_bytes;
    if (total > cap) return HC_ERR_OVERFLOW;

    uint8_t *body = out_buf + sizeof(Prsm01Header);
    size_t pos = 0u;
    memcpy(body + pos, &rail->hdr, sizeof(MrailV4Header));
    pos += sizeof(MrailV4Header);
    if (anchor_bytes > 0u) {
        memcpy(body + pos, rail->anchors, anchor_bytes);
        pos += anchor_bytes;
    }
    if (entry_bytes > 0u) {
        memcpy(body + pos, rail->entries, entry_bytes);
        pos += entry_bytes;
    }

    Prsm01Header ph;
    memset(&ph, 0, sizeof(ph));
    memcpy(ph.magic, "PRSM01\0\0", 8);
    ph.version = 1u;
    ph.n_anchors = rail->n_anchors;
    ph.n_entries = rail->hdr.n_entries;
    ph.anchor_stride = rail->hdr.anchor_stride;
    ph.body_crc32 = hc_crc32_ieee(body, body_bytes);
    hc_sha256(body, body_bytes, ph.body_sha256);
    memcpy(out_buf, &ph, sizeof(Prsm01Header));
    *out_len = total;
    return HC_OK;
}

int hc_prsm01_deserialize(const uint8_t *buf, size_t len, MrailV4Rail *out_rail) {
    if (!buf || !out_rail || len < sizeof(Prsm01Header) + sizeof(MrailV4Header)) return HC_ERR_FMT;
    Prsm01Header ph;
    memcpy(&ph, buf, sizeof(Prsm01Header));
    if (memcmp(ph.magic, "PRSM01\0\0", 8) != 0 || ph.version != 1u) return HC_ERR_FMT;

    size_t anchor_bytes = (size_t)ph.n_anchors * sizeof(Prsm01State);
    size_t entry_bytes = (size_t)ph.n_entries * sizeof(MrailV4Entry);
    size_t body_bytes = sizeof(MrailV4Header) + anchor_bytes + entry_bytes;
    if (sizeof(Prsm01Header) + body_bytes != len) return HC_ERR_FMT;

    const uint8_t *body = buf + sizeof(Prsm01Header);
    if (hc_crc32_ieee(body, body_bytes) != ph.body_crc32) return HC_ERR_CRC;
    uint8_t sha[32];
    hc_sha256(body, body_bytes, sha);
    if (memcmp(sha, ph.body_sha256, 32u) != 0) return HC_ERR_SHA;

    memset(out_rail, 0, sizeof(*out_rail));
    memcpy(&out_rail->hdr, body, sizeof(MrailV4Header));
    out_rail->n_anchors = ph.n_anchors;
    out_rail->cap_anchors = ph.n_anchors > 0u ? ph.n_anchors : 1u;
    out_rail->cap_entries = ph.n_entries > 0u ? ph.n_entries : 1u;
    out_rail->anchors = (Prsm01State *)calloc(out_rail->cap_anchors, sizeof(Prsm01State));
    out_rail->entries = (MrailV4Entry *)calloc(out_rail->cap_entries, sizeof(MrailV4Entry));
    if (!out_rail->anchors || !out_rail->entries) {
        hc_mrailv4_free(out_rail);
        return HC_ERR_NOMEM;
    }
    if (anchor_bytes > 0u) memcpy(out_rail->anchors, body + sizeof(MrailV4Header), anchor_bytes);
    if (entry_bytes > 0u) memcpy(out_rail->entries, body + sizeof(MrailV4Header) + anchor_bytes, entry_bytes);

    int crc = hc_mrailv4_verify_chain(out_rail, NULL);
    if (crc != HC_OK) {
        hc_mrailv4_free(out_rail);
        return crc;
    }
    if (out_rail->hdr.n_entries > 0u) {
        int rrc = hc_mrailv4_replay_o1(out_rail, out_rail->hdr.n_entries - 1u,
                                       &out_rail->live_state, NULL);
        if (rrc != HC_OK) {
            hc_mrailv4_free(out_rail);
            return rrc;
        }
    }
    return HC_OK;
}
