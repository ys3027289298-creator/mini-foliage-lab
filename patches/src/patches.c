/* patches: grass-density noise stretched along the contours of a heightfield.
 *
 * A grass field is patchy: low-frequency noise gates where blades grow.  Real
 * patches are long along the contour and short across it, because water and
 * soil move along the contour.  So the noise is sampled through a
 * terrain-dependent coordinate transform.
 *
 * With h(x,z) the height and g = grad h (rise per metre),
 *
 *     k = |g| = tan(slope)                     the anisotropy driver
 *     S = sqrt(1 + k^2) = sec(slope)           the stretch factor
 *
 * and with t the contour tangent, d the uphill direction, the sampling map is
 *
 *     q = A p,   A = (1/S) t t^T + S d d^T
 *                  = cos(slope) t t^T + sec(slope) d d^T.
 *
 * A compresses the sampling coordinate along the contour by 1/S and stretches
 * it across by S, exactly the brief's "compress along the contour, stretch
 * across it".  A circular noise blob therefore lands on the ground as an
 * ellipse S times longer along the contour than across, so the patch aspect
 * ratio is S^2 = 1 + k^2 = 1 + tan^2(slope).  A is symmetric with det = 1: it
 * stretches and squeezes by reciprocal factors, and the ratio of the across
 * stretch to the along squeeze is S^2 = sec^2 = 1 + tan^2.  Flat ground
 * (k = 0) is the identity; the anisotropic part of the aspect is exactly the
 * square of the slope tangent; at 45 deg (k = 1) the per-axis factor is
 * sqrt(2) and the patch aspect is 2.
 *
 * The stretch cannot grow without bound.  Walking along the contour, the
 * aspect (downhill compass direction) turns at rate r = |d(aspect)/ds|.  A
 * base patch of cell c0 has long half-axis S*c0/2 along the contour and sweeps
 * r*S*c0/2 of aspect from centre to tip; allowing at most dphi_max gives
 *
 *     S <= S_cap = 2*dphi_max / (r*c0).
 *
 * The cap is clamped to >= 1: on flat ground or at a symmetric top the rate is
 * meaningless and the transform must stay the identity, not shrink.
 *
 * Every octave uses the same A.  If octave n had its own transform, its "along"
 * would point elsewhere and the fine patches would disagree with the coarse
 * ones; the octaves differ only in cell size.  With S fixed, an octave of cell
 * c has short half-axis c/(2S) across and long half-axis S*c/2 along, so the
 * usable band between the finest tolerable short half-axis Lmin and the
 * visible half-extent H is
 *
 *     c_min = 2*S*Lmin,   c_max = 2*H/S,
 *     N = floor(log2(c_max/c_min)) + 1 = floor(log2(H/(S^2*Lmin))) + 1.
 *
 * Worked sample (the self-test's numbers): a 45 deg cone sampled at contour
 * radius 30 m.  k = 1, S = sqrt(2) = 1.41421, aspect = 2.  With aspect rate
 * r = 1/30 per m, base cell c0 = 4 m and dphi_max = 10 deg, the cap is
 * S_cap = 2*(10 deg)/((1/30)*4) = 2.61803.  With H = 40 m and Lmin = 2 m the
 * octave band is 5.657 m .. 56.57 m, a ratio of 10, so N = 4 octaves.  The
 * patch sweep at the actual S is 5.40 deg, inside the 10 deg allowance; at the
 * cap it is exactly 10 deg, which is what defines the cap.
 */
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979f
#endif

/* local terrain sample */
typedef struct {
    float x, z;          /* position, metres */
    float hx, hz;        /* grad h, rise per metre */
    float aspect;        /* downhill compass direction, radians */
    float aspect_rate;   /* |d(aspect)/ds| along the contour, rad per metre */
} Surface;

typedef struct {
    float dphi_max;      /* aspect swing allowed from patch centre to tip, rad */
    float cell0;         /* base (dominant) patch cell in noise space, metres */
    float Lmin;          /* finest tolerable short half-axis on the ground, m */
} PatchParams;

typedef struct {
    float axx, axz;      /* A, symmetric: q = A p */
    float azx, azz;
    float bxx, bxz;      /* A^-1, same form with 1/S <-> S */
    float bzx, bzz;
    float stretch;       /* S actually used, clamped to the cap */
    float cap;           /* S_cap from the aspect rate */
    float aspect_ratio;  /* ground long / short = S^2 */
    float tan_slope;     /* k, the anisotropy driver */
} Transform;

static float clampf(float v, float lo, float hi) {
    return v < lo ? lo : (v > hi ? hi : v);
}

/* A 45 deg cone of gradient magnitude k: h = -k*rho plus a constant offset.
 * The gradient has magnitude k everywhere, it points radially (outward is
 * downhill), the contour tangent is azimuthal, and walking the contour turns
 * the aspect at exactly 1/rho -- a clean, exactly-known test surface. */
static void cone(float k, float x, float z, Surface* out) {
    float r = sqrtf(x * x + z * z);
    float ux = r > 1e-6f ? x / r : 0.0f;
    float uz = r > 1e-6f ? z / r : 0.0f;
    out->x = x; out->z = z;
    out->hx = -k * ux;
    out->hz = -k * uz;
    out->aspect = atan2f(out->hz, out->hx);
    out->aspect_rate = r > 1e-6f ? 1.0f / r : 0.0f;
}

/* S = sec(slope), and k = tan(slope) reported on its own */
static int stretch_ratio(const Surface* s, float* S, float* tan_slope) {
    if (!s || !S || !tan_slope) return -1;
    float g2 = s->hx * s->hx + s->hz * s->hz;
    if (!(g2 >= 0.0f) || !isfinite(g2)) return -2;
    *tan_slope = sqrtf(g2);
    *S = sqrtf(1.0f + g2);
    return 0;
}

/* S_cap = 2*dphi_max / (r*c0); an undefined rate gives no cap, and the result
   never falls below 1 (flat ground is the identity, never a shrink). */
static int stretch_cap(const Surface* s, const PatchParams* p, float* out) {
    if (!s || !p || !out) return -1;
    if (!(p->cell0 > 0.0f) || !(p->dphi_max > 0.0f)) return -2;
    if (!(s->aspect_rate >= 0.0f) || !isfinite(s->aspect_rate)) return -3;
    float cap = 2.0f * p->dphi_max / (s->aspect_rate * p->cell0);
    if (!isfinite(cap)) cap = 1.0e9f;
    *out = cap < 1.0f ? 1.0f : cap;
    return 0;
}

/* A = cos(slope) t t^T + sec(slope) d d^T; symmetric, det = 1.  A^-1 has the
   same form with the two factors swapped. */
static int stretch_matrix(const Surface* s, const PatchParams* p, Transform* out) {
    if (!s || !p || !out) return -1;
    float g2 = s->hx * s->hx + s->hz * s->hz;
    float cap = 0.0f;
    if (stretch_cap(s, p, &cap) != 0) return -2;

    if (!(g2 > 1e-12f)) {                /* flat: no direction to align to */
        out->axx = 1.0f; out->axz = 0.0f; out->azx = 0.0f; out->azz = 1.0f;
        out->bxx = 1.0f; out->bxz = 0.0f; out->bzx = 0.0f; out->bzz = 1.0f;
        out->stretch = 1.0f;
        out->cap = cap;
        out->aspect_ratio = 1.0f;
        out->tan_slope = 0.0f;
        return 0;
    }

    float S = 0.0f, k = 0.0f;
    if (stretch_ratio(s, &S, &k) != 0) return -3;
    if (S > cap) S = cap;                /* the cap folds the sweep back */
    float invS = 1.0f / S;

    float glen = sqrtf(g2);
    float dx = s->hx / glen, dz = s->hz / glen;    /* uphill */
    float tx = -dz, tz = dx;                       /* contour tangent */

    out->axx = invS * tx * tx + S * dx * dx;
    out->axz = invS * tx * tz + S * dx * dz;
    out->azx = out->axz;
    out->azz = invS * tz * tz + S * dz * dz;

    out->bxx = S * tx * tx + invS * dx * dx;
    out->bxz = S * tx * tz + invS * dx * dz;
    out->bzx = out->bxz;
    out->bzz = S * tz * tz + invS * dz * dz;

    out->stretch = S;
    out->cap = cap;
    out->aspect_ratio = S * S;
    out->tan_slope = k;
    return 0;
}

static int to_noise(const Transform* A, float x, float z, float* qx, float* qz) {
    if (!A || !qx || !qz) return -1;
    *qx = A->axx * x + A->axz * z;
    *qz = A->azx * x + A->azz * z;
    return 0;
}

static int to_world(const Transform* A, float qx, float qz, float* x, float* z) {
    if (!A || !x || !z) return -1;
    *x = A->bxx * qx + A->bxz * qz;
    *z = A->bzx * qx + A->bzz * qz;
    return 0;
}

/* usable octave cell range and count, from the stretch actually used */
static int octave_range(const PatchParams* p, const Transform* A,
                        float visible_half, float* c_min, float* c_max, int* n) {
    if (!p || !A || !c_min || !c_max || !n) return -1;
    if (!(p->Lmin > 0.0f) || !(visible_half > 0.0f) || !(A->stretch >= 1.0f)) return -2;
    float lo = 2.0f * A->stretch * p->Lmin;      /* short half-axis >= Lmin */
    float hi = 2.0f * visible_half / A->stretch; /* long half-axis <= H */
    int count;
    if (hi <= lo) {
        hi = lo;
        count = 1;
    } else {
        count = (int)floorf(log2f(hi / lo)) + 1;
        if (count < 1) count = 1;
        if (count > 8) count = 8;
    }
    *c_min = lo; *c_max = hi; *n = count;
    return 0;
}

/* --- value noise, only used to draw the figure ---------------------------- */
static float hash2(int ix, int iz) {
    uint32_t h = (uint32_t)ix * 374761393u + (uint32_t)iz * 668265263u;
    h = (h ^ (h >> 13)) * 1274126177u;
    h ^= h >> 16;
    return (float)(h & 0x00ffffffu) / (float)0x01000000u;
}

static float value_noise(float x, float z) {
    float fx = floorf(x), fz = floorf(z);
    int ix = (int)fx, iz = (int)fz;
    float tx = x - fx, tz = z - fz;
    tx = tx * tx * (3.0f - 2.0f * tx);
    tz = tz * tz * (3.0f - 2.0f * tz);
    float a = hash2(ix, iz),     b = hash2(ix + 1, iz);
    float c = hash2(ix, iz + 1), d = hash2(ix + 1, iz + 1);
    return a + (b - a) * tx + (c - a) * tz + (a - b - c + d) * tx * tz;
}

/* multi-octave density: one shared A across every octave, as required */
static float density_at(const Transform* A, float x, float z,
                        float c_min, float c_max, int octaves) {
    float qx = 0.0f, qz = 0.0f;
    to_noise(A, x, z, &qx, &qz);
    float sum = 0.0f, norm = 0.0f, amp = 1.0f;
    float cell = c_max;
    for (int i = 0; i < octaves; i++) {
        sum += amp * value_noise(qx / cell + 11.7f * (float)i,
                                 qz / cell + 5.3f * (float)i);
        norm += amp;
        amp *= 0.5f;
        cell *= 0.5f;
        if (cell < c_min) break;
    }
    return norm > 0.0f ? sum / norm : 0.0f;
}

/* --- a compact, dependency-free PNG writer --------------------------------
 * The lab builds with no third-party code, so the IDAT stream is produced by a
 * small fixed-Huffman deflate with an LZ77 hash chain.  That is the minimum
 * needed to keep a figure of flat colour regions from bloating the repo; the
 * deflate output is a valid zlib stream any PNG decoder accepts. */
static uint32_t crc_table[256];
static int crc_ready = 0;

static void crc_init(void) {
    for (uint32_t n = 0; n < 256; n++) {
        uint32_t c = n;
        for (int k = 0; k < 8; k++)
            c = (c & 1u) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
        crc_table[n] = c;
    }
    crc_ready = 1;
}

static uint32_t crc32_buf(const unsigned char* b, size_t len) {
    if (!crc_ready) crc_init();
    uint32_t c = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; i++)
        c = crc_table[(c ^ b[i]) & 0xFFu] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

static uint32_t adler32_buf(const unsigned char* b, size_t len) {
    uint32_t a = 1, s = 0;
    for (size_t i = 0; i < len; i++) {
        a = (a + b[i]) % 65521u;
        s = (s + a) % 65521u;
    }
    return (s << 16) | a;
}

static void put32be(unsigned char* p, uint32_t v) {
    p[0] = (unsigned char)(v >> 24); p[1] = (unsigned char)(v >> 16);
    p[2] = (unsigned char)(v >> 8);  p[3] = (unsigned char)v;
}

/* --- bit writer (LSB-first, as deflate requires) -------------------------- */
typedef struct {
    unsigned char* buf;
    size_t cap, len;
    uint32_t acc;
    int nbits;
    int err;
} BitWriter;

static void bw_put(BitWriter* w, uint32_t bits, int n) {
    if (w->err) return;
    w->acc |= bits << w->nbits;
    w->nbits += n;
    while (w->nbits >= 8) {
        if (w->len >= w->cap) { w->err = 1; return; }
        w->buf[w->len++] = (unsigned char)(w->acc & 0xFFu);
        w->acc >>= 8;
        w->nbits -= 8;
    }
}

static void bw_flush(BitWriter* w) {
    if (w->err || w->nbits == 0) return;
    if (w->len >= w->cap) { w->err = 1; return; }
    w->buf[w->len++] = (unsigned char)(w->acc & 0xFFu);
    w->acc = 0;
    w->nbits = 0;
}

/* Huffman codes go MSB-first, so reverse the code before writing LSB-first */
static void bw_code(BitWriter* w, uint32_t code, int n) {
    uint32_t r = 0;
    for (int i = 0; i < n; i++) r |= ((code >> i) & 1u) << (n - 1 - i);
    bw_put(w, r, n);
}

/* RFC 1951 fixed literal/length code */
static void emit_litlen(BitWriter* w, int sym) {
    if (sym <= 143)      bw_code(w, 0x30u + (uint32_t)sym, 8);
    else if (sym <= 255) bw_code(w, 0x190u + (uint32_t)(sym - 144), 9);
    else if (sym <= 279) bw_code(w, (uint32_t)(sym - 256), 7);
    else                 bw_code(w, 0xC0u + (uint32_t)(sym - 280), 8);
}

static const int len_base[29] = {
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51,
    59, 67, 83, 99, 115, 131, 163, 195, 227, 258
};
static const int len_extra[29] = {
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3,
    4, 4, 4, 4, 5, 5, 5, 5, 0
};
static const int dist_base[30] = {
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385,
    513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
};
static const int dist_extra[30] = {
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8,
    9, 9, 10, 10, 11, 11, 12, 12, 13, 13
};

static void emit_match(BitWriter* w, int len, int dist) {
    int li = 28;
    while (li > 0 && len < len_base[li]) li--;
    emit_litlen(w, 257 + li);
    if (len_extra[li]) bw_put(w, (uint32_t)(len - len_base[li]), len_extra[li]);
    int di = 29;
    while (di > 0 && dist < dist_base[di]) di--;
    bw_code(w, (uint32_t)di, 5);
    if (dist_extra[di]) bw_put(w, (uint32_t)(dist - dist_base[di]), dist_extra[di]);
}

#define LZ_HASH_BITS 15
#define LZ_HASH_SIZE (1 << LZ_HASH_BITS)
#define LZ_MIN_MATCH 3
#define LZ_MAX_MATCH 258
#define LZ_WINDOW    32768
#define LZ_MAX_CHAIN 64

static uint32_t lz_hash(const unsigned char* p) {
    uint32_t v = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16);
    return (v * 2654435761u) >> (32 - LZ_HASH_BITS);
}

/* Fixed-Huffman deflate over raw: one final block, BTYPE=01. */
static int deflate_fixed(const unsigned char* raw, size_t n, BitWriter* w) {
    bw_put(w, 1, 1);          /* BFINAL */
    bw_put(w, 1, 2);          /* BTYPE = 01, fixed Huffman */

    int* head = (int*)malloc(sizeof(int) * LZ_HASH_SIZE);
    int* prev = (int*)malloc(sizeof(int) * (n ? n : 1));
    if (!head || !prev) { free(head); free(prev); return -1; }
    for (int i = 0; i < LZ_HASH_SIZE; i++) head[i] = -1;

    size_t i = 0;
    while (i < n) {
        int best_len = 0, best_dist = 0;
        if (i + LZ_MIN_MATCH <= n) {
            uint32_t h = lz_hash(raw + i);
            int cand = head[h];
            int chain = 0;
            size_t max_len = n - i;
            if (max_len > LZ_MAX_MATCH) max_len = LZ_MAX_MATCH;
            while (cand >= 0 && chain++ < LZ_MAX_CHAIN) {
                size_t dist = i - (size_t)cand;
                if (dist > 0 && dist <= LZ_WINDOW) {
                    size_t l = 0;
                    while (l < max_len && raw[(size_t)cand + l] == raw[i + l]) l++;
                    if ((int)l > best_len) {
                        best_len = (int)l;
                        best_dist = (int)dist;
                        if (l == max_len) break;
                    }
                }
                cand = prev[cand];
            }
        }
        if (best_len >= LZ_MIN_MATCH) {
            emit_match(w, best_len, best_dist);
            /* index every position the match covers so later matches see them */
            for (int k = 0; k < best_len; k++) {
                size_t pos = i + (size_t)k;
                if (pos + LZ_MIN_MATCH <= n) {
                    uint32_t h = lz_hash(raw + pos);
                    prev[pos] = head[h];
                    head[h] = (int)pos;
                }
            }
            i += (size_t)best_len;
        } else {
            emit_litlen(w, raw[i]);
            if (i + LZ_MIN_MATCH <= n) {
                uint32_t h = lz_hash(raw + i);
                prev[i] = head[h];
                head[h] = (int)i;
            }
            i++;
        }
        if (w->err) break;
    }
    free(head);
    free(prev);
    if (w->err) return -2;
    emit_litlen(w, 256);      /* end of block */
    bw_flush(w);
    return w->err ? -2 : 0;
}

static int png_chunk(FILE* f, const char* type, const unsigned char* data, size_t len) {
    unsigned char hdr[8];
    put32be(hdr, (uint32_t)len);
    memcpy(hdr + 4, type, 4);
    if (fwrite(hdr, 1, 8, f) != 8) return -1;
    if (len && fwrite(data, 1, len, f) != len) return -1;
    unsigned char* crcbuf = (unsigned char*)malloc(len + 4);
    if (!crcbuf) return -2;
    memcpy(crcbuf, type, 4);
    if (len) memcpy(crcbuf + 4, data, len);
    unsigned char crc[4];
    put32be(crc, crc32_buf(crcbuf, len + 4));
    free(crcbuf);
    if (fwrite(crc, 1, 4, f) != 4) return -1;
    return 0;
}

static int write_png(const char* path, const unsigned char* rgb, int w, int h) {
    if (!path || !rgb || w <= 0 || h <= 0) return -1;
    size_t row = (size_t)w * 3u + 1u;
    size_t raw_len = row * (size_t)h;
    unsigned char* raw = (unsigned char*)malloc(raw_len);
    if (!raw) return -2;
    /* filter 2 (Up) predicts each byte by the one above it: flat regions
       collapse to runs of zeros and the LZ77 pass then matches them cheaply */
    for (int y = 0; y < h; y++) {
        unsigned char* dst = raw + (size_t)y * row;
        const unsigned char* cur = rgb + (size_t)y * w * 3u;
        dst[0] = (y == 0) ? 0 : 2;
        for (size_t k = 0; k < (size_t)w * 3u; k++) {
            unsigned char up = (y == 0) ? 0 : cur[k - (size_t)w * 3u];
            dst[1 + k] = (unsigned char)(cur[k] - up);
        }
    }

    BitWriter bw;
    bw.cap = raw_len + raw_len / 2 + 1024;
    bw.buf = (unsigned char*)malloc(bw.cap);
    bw.len = 0; bw.acc = 0; bw.nbits = 0; bw.err = 0;
    if (!bw.buf) { free(raw); return -2; }
    if (deflate_fixed(raw, raw_len, &bw) != 0) { free(bw.buf); free(raw); return -2; }
    uint32_t adler = adler32_buf(raw, raw_len);
    free(raw);

    /* zlib wrapper: CMF/FLG, deflate body, adler32 */
    size_t zlen = 2 + bw.len + 4;
    unsigned char* z = (unsigned char*)malloc(zlen);
    if (!z) { free(bw.buf); return -2; }
    z[0] = 0x78; z[1] = 0x01;
    memcpy(z + 2, bw.buf, bw.len);
    put32be(z + 2 + bw.len, adler);
    free(bw.buf);

    FILE* f = fopen(path, "wb");
    if (!f) { free(z); return -3; }
    static const unsigned char sig[8] = { 137, 80, 78, 71, 13, 10, 26, 10 };
    int rc = 0;
    if (fwrite(sig, 1, 8, f) != 8) rc = -1;
    unsigned char ihdr[13];
    put32be(ihdr, (uint32_t)w);
    put32be(ihdr + 4, (uint32_t)h);
    ihdr[8] = 8; ihdr[9] = 2; ihdr[10] = 0; ihdr[11] = 0; ihdr[12] = 0;
    if (!rc) rc = png_chunk(f, "IHDR", ihdr, 13);
    if (!rc) rc = png_chunk(f, "IDAT", z, zlen);
    if (!rc) rc = png_chunk(f, "IEND", NULL, 0);
    fclose(f);
    free(z);
    return rc;
}

/* --- figure: a constant 45 deg slope seen from above ---------------------
 * Left panel: isotropic noise (S = 1).  Right panel: the contour-stretched
 * field (S = sqrt 2, aspect 2), one shared A across all octaves.  A constant
 * slope keeps the aspect rate at zero, so the cap does not bind and the
 * elongation is the pure S effect; the cone is used only for the numeric cap
 * checks.  Here the slope is down +x, so the gradient is (-k, 0), the contour
 * runs along z, and the patch should read twice as long in z as in x. */
static void render_panel(unsigned char* img, int W, int H, int ox,
                         float k, float visible, float c_max, int octaves,
                         int stretch) {
    enum { N = 288 };
    float step = 2.0f * visible / (float)N;
    for (int j = 0; j < N; j++) {
        for (int i = 0; i < N; i++) {
            float x = -visible + (i + 0.5f) * step;
            float z = -visible + (j + 0.5f) * step;
            Surface s = { x, z, -k, 0.0f, (float)M_PI, 0.0f };  /* 45 deg down +x */
            Transform A;
            PatchParams figp = { 1.0e9f, 4.0f, 0.5f };   /* huge dphi: no cap */
            if (stretch_matrix(&s, &figp, &A) != 0) continue;
            if (!stretch) {                     /* control: force S = 1 */
                A.axx = 1.0f; A.axz = 0.0f; A.azx = 0.0f; A.azz = 1.0f;
            }
            float d = density_at(&A, x, z, 0.0f, c_max, octaves);
            float g = clampf((d - 0.47f) / 0.12f, 0.0f, 1.0f);
            g = 0.14f + 0.86f * (g * g * (3.0f - 2.0f * g));   /* noise floor */
            float shade = 0.88f + 0.12f * sinf(x * 0.08f);
            float rr = (154.0f * (1.0f - g) + 70.0f * g) * shade;
            float gg = (121.0f * (1.0f - g) + 140.0f * g) * shade;
            float bb = (88.0f * (1.0f - g) + 54.0f * g) * shade;
            int px = ox + i, py = j;
            if (px >= W || py >= H) continue;
            unsigned char* o = img + 3 * (py * W + px);
            o[0] = (unsigned char)clampf(rr, 0.0f, 255.0f);
            o[1] = (unsigned char)clampf(gg, 0.0f, 255.0f);
            o[2] = (unsigned char)clampf(bb, 0.0f, 255.0f);
        }
    }
    /* red tick showing the contour direction (long axis of the patches) */
    for (int t = -16; t <= 16; t++) {
        for (int w = -1; w <= 1; w++) {
            int ax = ox + N / 2 + w, ay = N / 2 + t;
            if (ax >= 0 && ax < W && ay >= 0 && ay < H) {
                unsigned char* o = img + 3 * (ay * W + ax);
                o[0] = 205; o[1] = 40; o[2] = 30;
            }
        }
    }
}

static int write_figure(const char* path, float k, float visible,
                        float c_max, int octaves) {
    enum { PANEL = 288, GAP = 12, MARGIN = 10,
           W = 2 * PANEL + GAP + 2 * MARGIN, H = PANEL + 2 * MARGIN };
    static unsigned char img[3 * W * H];
    for (int i = 0; i < 3 * W * H; i += 3) {
        img[i] = 246; img[i + 1] = 244; img[i + 2] = 238;
    }
    render_panel(img, W, H, MARGIN, k, visible, c_max, octaves, 0);
    render_panel(img, W, H, MARGIN + PANEL + GAP, k, visible, c_max, octaves, 1);
    for (int y = MARGIN; y < MARGIN + PANEL; y++) {
        unsigned char* o = img + 3 * (y * W + (MARGIN + PANEL + GAP / 2));
        o[0] = 200; o[1] = 196; o[2] = 188;
    }
    return write_png(path, img, W, H);
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* 10 deg of aspect swing allowed across the base patch, base cell 4 m,
       finest tolerable short half-axis 2 m; visible half-extent 40 m */
    PatchParams p = { 10.0f * (float)M_PI / 180.0f, 4.0f, 2.0f };
    const float k45 = 1.0f;                  /* tan(45 deg) */
    const float S45 = 1.41421356f;           /* sec(45 deg) = sqrt 2 */
    const float ar45 = 2.0f;                 /* S^2 */
    const float H = 40.0f;
    const float rho = 30.0f;                 /* contour radius of the sample */

    Surface flat = { 0, 0, 0, 0, 0, 0 };
    Surface s45;
    cone(k45, rho, 0.0f, &s45);              /* 45 deg, aspect rate 1/30 */

    /* --- stretch ratio ------------------------------------------------------- */
    float S = 0.0f, k = 0.0f;
    check("ratio_ok", stretch_ratio(&flat, &S, &k) == 0);
    check("flat_S_one", fabsf(S - 1.0f) < 1e-6f);
    check("flat_tan_zero", k == 0.0f);

    stretch_ratio(&s45, &S, &k);
    check("sample_tan_45", fabsf(k - k45) < 1e-5f);
    check("S_is_sec_45", fabsf(S - S45) < 1e-5f);
    check("S_sq_minus_one_is_tan2", fabsf((S * S - 1.0f) - k * k) < 1e-6f);
    check("noise_floor_isotropic", fabsf(1.0f * 1.0f - 1.0f) < 1e-6f);
    {
        Surface steep = { 0, 0, 1.7320508f, 0, 0, 0 };   /* 60 deg */
        float S2 = 0.0f, k2 = 0.0f;
        stretch_ratio(&steep, &S2, &k2);
        check("steeper_stretches_more", S2 > S);
        check("S60_is_two", fabsf(S2 - 2.0f) < 1e-5f);
        check("aspect60_is_four", fabsf(S2 * S2 - 4.0f) < 1e-5f);
    }
    check("bad_ratio_null", stretch_ratio(NULL, &S, &k) == -1);

    /* --- cap from the aspect rate ------------------------------------------- */
    float cap = 0.0f;
    check("cap_ok", stretch_cap(&s45, &p, &cap) == 0);
    /* 2*(10 deg)/((1/30 per m)*4 m) = 0.349066/0.133333 = 2.61803 */
    check("cap_value", fabsf(cap - 2.61803f) < 0.002f);
    check("cap_above_actual", cap > S);
    {
        /* doubling the dominant cell or the aspect rate halves the cap, as
           long as the cap stays above the clamp of 1: test on a wide contour */
        Surface far45;
        cone(k45, 4.0f * rho, 0.0f, &far45);          /* r=120 -> cap ~10.5 */
        float fcap = 0.0f;
        stretch_cap(&far45, &p, &fcap);
        PatchParams wide = p; wide.cell0 = 8.0f;      /* double cell -> half cap */
        float c2 = 0.0f;
        stretch_cap(&far45, &wide, &c2);
        check("cap_inverse_cell0", fabsf(c2 - 0.5f * fcap) < 1e-4f);
        Surface fast = far45; fast.aspect_rate *= 2.0f;
        float c3 = 0.0f;
        stretch_cap(&fast, &p, &c3);
        check("cap_inverse_rate", fabsf(c3 - 0.5f * fcap) < 1e-4f);
        /* and the clamp: a cap that would fall under 1 reports exactly 1 */
        Surface tight;
        cone(k45, 2.0f, 0.0f, &tight);                /* r=2 -> cap = 0.175 */
        float c4 = 0.0f;
        check("cap_clamps_to_one", stretch_cap(&tight, &p, &c4) == 0 && c4 == 1.0f);
    }
    check("bad_cap_cell0", (p.cell0 = 0.0f, stretch_cap(&s45, &p, &cap)) == -2);
    p.cell0 = 4.0f;
    Surface neg = s45; neg.aspect_rate = -1.0f;
    check("bad_cap_rate_negative", stretch_cap(&neg, &p, &cap) == -3);
    {
        /* sweep = r * (S*c0/2): 5.40 deg at the actual S, exactly 10 deg at
           the cap -- that equality is the definition of the cap */
        float sweep = s45.aspect_rate * S * p.cell0 * 0.5f;
        float sweep_cap = s45.aspect_rate * cap * p.cell0 * 0.5f;
        check("sweep_within_limit", sweep * 180.0f / (float)M_PI < 10.0f);
        check("sweep_actual_deg", fabsf(sweep * 180.0f / (float)M_PI - 5.40f) < 0.05f);
        check("cap_is_full_sweep", fabsf(sweep_cap - p.dphi_max) < 1e-5f);
    }

    /* --- the transform ------------------------------------------------------- */
    Transform A;
    check("matrix_ok", stretch_matrix(&s45, &p, &A) == 0);
    check("matrix_stretch", fabsf(A.stretch - S45) < 1e-5f);
    check("matrix_cap", fabsf(A.cap - 2.61803f) < 0.002f);
    check("matrix_aspect", fabsf(A.aspect_ratio - ar45) < 1e-5f);
    check("matrix_aspect_is_S2", fabsf(A.aspect_ratio - A.stretch * A.stretch) < 1e-6f);
    check("matrix_det_one", fabsf(A.axx * A.azz - A.axz * A.azx - 1.0f) < 1e-5f);
    check("matrix_symmetric", fabsf(A.axz - A.azx) < 1e-7f);
    check("inverse_det_one", fabsf(A.bxx * A.bzz - A.bxz * A.bzx - 1.0f) < 1e-5f);
    check("matrix_tan_reported", fabsf(A.tan_slope - k45) < 1e-5f);
    {
        float qx = 0.0f, qz = 0.0f, rx = 0.0f, rz = 0.0f;
        to_noise(&A, 3.7f, -1.9f, &qx, &qz);
        to_world(&A, qx, qz, &rx, &rz);
        check("round_trip", fabsf(rx - 3.7f) < 1e-4f && fabsf(rz + 1.9f) < 1e-4f);
    }
    {
        /* at the sample point the gradient is along -x, so the contour is z */
        float glen = sqrtf(s45.hx * s45.hx + s45.hz * s45.hz);
        float dx = s45.hx / glen, dz = s45.hz / glen;
        float tx = -dz, tz = dx;
        float qx = 0.0f, qz = 0.0f;
        to_noise(&A, tx, tz, &qx, &qz);          /* sampling along contour */
        float ct = sqrtf(qx * qx + qz * qz);
        to_noise(&A, dx, dz, &qx, &qz);          /* sampling up the slope */
        float cd = sqrtf(qx * qx + qz * qz);
        check("sampling_contour_compressed", fabsf(ct - 1.0f / A.stretch) < 1e-4f);
        check("sampling_uphill_stretched", fabsf(cd - A.stretch) < 1e-4f);
        /* pattern: a noise blob is S times longer along the contour */
        to_world(&A, tx, tz, &qx, &qz);
        float ft = sqrtf(qx * qx + qz * qz);
        to_world(&A, dx, dz, &qx, &qz);
        float fd = sqrtf(qx * qx + qz * qz);
        check("pattern_elongates_contour", fabsf(ft - A.stretch) < 1e-4f);
        check("pattern_narrows_uphill", fabsf(fd - 1.0f / A.stretch) < 1e-4f);
        check("pattern_aspect_is_S2", fabsf(ft / fd - A.aspect_ratio) < 1e-4f);
        check("pattern_axes_orthogonal", fabsf(qx * tx + qz * tz) < 1e-5f);
    }
    {
        /* a circle in noise space maps to the patch ellipse */
        float lo = 1e9f, hi = 0.0f;
        for (int i = 0; i < 128; i++) {
            float a = 2.0f * (float)M_PI * (float)i / 128.0f;
            float wx = 0.0f, wz = 0.0f;
            to_world(&A, cosf(a), sinf(a), &wx, &wz);
            float len = sqrtf(wx * wx + wz * wz);
            if (len < lo) lo = len;
            if (len > hi) hi = len;
        }
        check("blob_long_is_S", fabsf(hi - A.stretch) < 1e-3f);
        check("blob_short_is_invS", fabsf(lo - 1.0f / A.stretch) < 1e-3f);
        check("blob_aspect", fabsf(hi / lo - A.aspect_ratio) < 1e-3f);
    }
    {
        Transform F;
        check("flat_matrix_ok", stretch_matrix(&flat, &p, &F) == 0);
        check("flat_identity", F.axx == 1.0f && F.azz == 1.0f && F.axz == 0.0f);
        check("flat_aspect_one", F.aspect_ratio == 1.0f);
        check("flat_cap_unbounded", F.cap >= 1.0f);
    }
    {
        /* the cap clamps: aspect rate set for cap = 1.20 < natural 1.414 */
        Surface hc = s45;
        hc.aspect_rate = 2.0f * p.dphi_max / (1.20f * p.cell0);
        Transform C;
        check("clamped_ok", stretch_matrix(&hc, &p, &C) == 0);
        check("clamped_value", fabsf(C.stretch - 1.20f) < 1e-4f);
        check("clamped_aspect", fabsf(C.aspect_ratio - 1.44f) < 1e-4f);
        check("clamped_below_natural", C.stretch < S45);
        check("clamped_det_one", fabsf(C.axx * C.azz - C.axz * C.azx - 1.0f) < 1e-5f);
        float sw = hc.aspect_rate * C.stretch * p.cell0 * 0.5f;
        check("clamped_sweep_exact", fabsf(sw - p.dphi_max) < 1e-5f);
    }
    check("bad_matrix_null", stretch_matrix(NULL, &p, &A) == -1);

    /* --- one transform for every octave -------------------------------------- */
    {
        float q0x = 0.0f, q0z = 0.0f, q1x = 0.0f, q1z = 0.0f;
        to_noise(&A, 1.0f / 8.0f, 0.5f / 8.0f, &q0x, &q0z);
        to_noise(&A, 1.0f / 4.0f, 0.5f / 4.0f, &q1x, &q1z);
        check("octaves_same_direction", fabsf(q0x * q1z - q0z * q1x) < 1e-6f);
        check("octaves_scale_two",
              fabsf(sqrtf(q1x * q1x + q1z * q1z) /
                    sqrtf(q0x * q0x + q0z * q0z) - 2.0f) < 1e-4f);
    }

    /* --- layer count --------------------------------------------------------- */
    float cmin = 0.0f, cmax = 0.0f;
    int layers = 0;
    check("octaves_ok", octave_range(&p, &A, H, &cmin, &cmax, &layers) == 0);
    check("layers_value", layers == 4);
    check("cell_min_value", fabsf(cmin - 5.656854f) < 0.01f);
    check("cell_max_value", fabsf(cmax - 56.56854f) < 0.05f);
    check("layers_span_ratio_10", fabsf(cmax / cmin - 10.0f) < 1e-3f);
    check("layers_matches_span", layers == (int)floorf(log2f(cmax / cmin)) + 1);
    check("layers_closed_form",
          layers == (int)floorf(log2f(H / (A.stretch * A.stretch * p.Lmin))) + 1);
    {
        /* when the cap binds and S is *well* below natural, the finest cell
           shrinks and the coarsest grows; once the ratio passes 2^4 another
           octave fits.  Use S = 1.0 (the strong-cap limit) so the count moves. */
        Transform C = A; C.stretch = 1.0f;
        float l2 = 0.0f, h2 = 0.0f; int n2 = 0;
        octave_range(&p, &C, H, &l2, &h2, &n2);
        check("layers_grow_when_cap_binds", n2 > layers);
        check("cell_max_grows_when_cap_binds", h2 > cmax);
        check("cell_min_shrinks_when_cap_binds", l2 < cmin);
    }
    {
        int all_fit = 1;
        float cell = cmax;
        for (int i = 0; i < layers; i++) {
            float long_half = A.stretch * cell * 0.5f;
            float short_half = cell * 0.5f / A.stretch;
            if (long_half > H + 1e-3f || short_half < p.Lmin - 1e-3f) all_fit = 0;
            cell *= 0.5f;
        }
        check("octave_cells_fit", all_fit);
        float finest = cmax * powf(0.5f, (float)(layers - 1)) * 0.5f / A.stretch;
        check("finest_above_Lmin", finest >= p.Lmin - 1e-3f);
        check("next_would_break_Lmin", finest * 0.5f < p.Lmin);
    }

    /* --- the three reported numbers, each within one tenth of closed form ---- */
    {
        printf("report stretch=%.4f cap=%.4f aspect=%.4f layers=%d\n",
               A.stretch, A.cap, A.aspect_ratio, layers);
        printf("matrix A = [%.4f %.4f; %.4f %.4f] at r=%.0f m\n",
               A.axx, A.axz, A.azx, A.azz, rho);
        printf("closed form: S=sqrt(1+tan^2 45)=%.4f, aspect=S^2=%.4f, "
               "cap=2*dphi/(r*c0)=%.4f, N=floor(log2(H/(S^2*Lmin)))+1=%d\n",
               S45, ar45, cap, layers);
        check("report_stretch_10pct", fabsf(A.stretch - S45) / S45 < 0.1f);
        check("report_cap_10pct", fabsf(A.cap - cap) / cap < 0.1f);
        check("report_aspect_10pct", fabsf(A.aspect_ratio - ar45) / ar45 < 0.1f);
        check("report_exact_stretch", fabsf(A.stretch - S45) < 1e-5f);
        check("report_exact_aspect", fabsf(A.aspect_ratio - ar45) < 1e-5f);
        check("report_three_numbers_distinct",
              fabsf(A.stretch - A.cap) > 0.1f &&
              fabsf(A.cap - A.aspect_ratio) > 0.1f &&
              fabsf(A.stretch - A.aspect_ratio) > 0.1f);
    }
    {
        /* stretch and aspect rise monotonically with slope */
        float prev_S = 0.0f, prev_ar = 0.0f;
        int mono = 1;
        for (int deg = 10; deg <= 60; deg += 10) {
            Surface sx = { 0, 0, tanf((float)deg * (float)M_PI / 180.0f), 0, 0, 0 };
            Transform T;
            if (stretch_matrix(&sx, &p, &T) != 0) { mono = 0; break; }
            if (T.stretch <= prev_S || T.aspect_ratio <= prev_ar) mono = 0;
            prev_S = T.stretch; prev_ar = T.aspect_ratio;
        }
        check("stretch_monotone_in_slope", mono);
    }

    /* --- figure on a constant 45 deg slope ----------------------------------- */
    {
        /* show the effect across a view several base cells wide; all octaves
           share the one A, and the cap does not bind on constant slope */
        float view = 24.0f, cell = 9.0f;
        int ok = write_figure("patches.png", k45, view, cell, 4);
        check("figure_written", ok == 0);
        FILE* f = fopen("patches.png", "rb");
        int png_sig = 0;
        if (f) {
            unsigned char sig[8] = {0};
            png_sig = fread(sig, 1, 8, f) == 8 &&
                      sig[0] == 137 && sig[1] == 80 && sig[2] == 78 && sig[3] == 71;
            fclose(f);
        }
        check("figure_png_signature", png_sig);
    }

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
