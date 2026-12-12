/* RFC 1321 MD5 (P1a Task 7): the npl_md5= and spl_md5= fields of the trace machine line
 * (docs/specs/trace-v1.md §2.2), which harness/blas.py:104-110 md5() computes with
 * hashlib.md5. The message is read byte by byte into little-endian words, so the
 * result does not depend on the host's byte order or alignment. */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "fidesc_internal.h"

typedef struct md5_ctx {
    uint32_t a, b, c, d;     /* chaining state (RFC 1321 §3.3) */
    uint64_t len;            /* bytes hashed so far; the bit count is len * 8 mod 2^64 */
    unsigned char buf[64];   /* pending bytes of the current block */
    size_t fill;             /* number of pending bytes, 0-63 */
} md5_ctx;

/* T[i] = floor(2^32 * |sin(i + 1)|) (RFC 1321 §3.4). */
static const uint32_t md5_t[64] = {
    0xd76aa478u, 0xe8c7b756u, 0x242070dbu, 0xc1bdceeeu,
    0xf57c0fafu, 0x4787c62au, 0xa8304613u, 0xfd469501u,
    0x698098d8u, 0x8b44f7afu, 0xffff5bb1u, 0x895cd7beu,
    0x6b901122u, 0xfd987193u, 0xa679438eu, 0x49b40821u,
    0xf61e2562u, 0xc040b340u, 0x265e5a51u, 0xe9b6c7aau,
    0xd62f105du, 0x02441453u, 0xd8a1e681u, 0xe7d3fbc8u,
    0x21e1cde6u, 0xc33707d6u, 0xf4d50d87u, 0x455a14edu,
    0xa9e3e905u, 0xfcefa3f8u, 0x676f02d9u, 0x8d2a4c8au,
    0xfffa3942u, 0x8771f681u, 0x6d9d6122u, 0xfde5380cu,
    0xa4beea44u, 0x4bdecfa9u, 0xf6bb4b60u, 0xbebfbc70u,
    0x289b7ec6u, 0xeaa127fau, 0xd4ef3085u, 0x04881d05u,
    0xd9d4d039u, 0xe6db99e5u, 0x1fa27cf8u, 0xc4ac5665u,
    0xf4292244u, 0x432aff97u, 0xab9423a7u, 0xfc93a039u,
    0x655b59c3u, 0x8f0ccc92u, 0xffeff47du, 0x85845dd1u,
    0x6fa87e4fu, 0xfe2ce6e0u, 0xa3014314u, 0x4e0811a1u,
    0xf7537e82u, 0xbd3af235u, 0x2ad7d2bbu, 0xeb86d391u,
};

/* Left-rotation amounts of the four rounds (RFC 1321 §3.4). */
static const unsigned md5_s[64] = {
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22,
    5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20,
    4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
    6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
};

static uint32_t rotl32(uint32_t x, unsigned s)
{
    return (x << s) | (x >> (32u - s));
}

/* One 64-byte block (RFC 1321 §3.4): rounds F, G, H, I with message word order
 * k, (1 + 5k), (5 + 3k), 7k mod 16. */
static void md5_block(md5_ctx *ctx, const unsigned char *p)
{
    uint32_t m[16], a = ctx->a, b = ctx->b, c = ctx->c, d = ctx->d, f, tmp;
    unsigned i, g;

    for (i = 0; i < 16; i++)
        m[i] = (uint32_t) p[4 * i] | (uint32_t) p[4 * i + 1] << 8
               | (uint32_t) p[4 * i + 2] << 16 | (uint32_t) p[4 * i + 3] << 24;
    for (i = 0; i < 64; i++) {
        if (i < 16) {
            f = (b & c) | (~b & d);
            g = i;
        } else if (i < 32) {
            f = (b & d) | (c & ~d);
            g = (5 * i + 1) & 15;
        } else if (i < 48) {
            f = b ^ c ^ d;
            g = (3 * i + 5) & 15;
        } else {
            f = c ^ (b | ~d);
            g = (7 * i) & 15;
        }
        tmp = d;
        d = c;
        c = b;
        b = b + rotl32(a + f + md5_t[i] + m[g], md5_s[i]);
        a = tmp;
    }
    ctx->a += a;
    ctx->b += b;
    ctx->c += c;
    ctx->d += d;
}

static void md5_init(md5_ctx *ctx)
{
    ctx->a = 0x67452301u;
    ctx->b = 0xefcdab89u;
    ctx->c = 0x98badcfeu;
    ctx->d = 0x10325476u;
    ctx->len = 0;
    ctx->fill = 0;
}

static void md5_update(md5_ctx *ctx, const unsigned char *p, size_t len)
{
    size_t k;

    ctx->len += len;
    if (ctx->fill > 0) {
        k = 64 - ctx->fill;
        if (k > len)
            k = len;
        memcpy(ctx->buf + ctx->fill, p, k);
        ctx->fill += k;
        p += k;
        len -= k;
        if (ctx->fill < 64)
            return;
        md5_block(ctx, ctx->buf);
        ctx->fill = 0;
    }
    for (; len >= 64; p += 64, len -= 64)
        md5_block(ctx, p);
    if (len > 0)
        memcpy(ctx->buf, p, len);
    ctx->fill = len;
}

/* Padding (RFC 1321 §3.1-3.2): 0x80, zeros up to 56 mod 64, then the message length in
 * bits as 8 little-endian bytes; the digest is a, b, c, d as little-endian bytes. */
static void md5_final(md5_ctx *ctx, char hex[33])
{
    static const unsigned char pad[64] = { 0x80 };
    static const char digits[] = "0123456789abcdef";
    unsigned char lenbytes[8], out[16];
    uint64_t nbits = ctx->len * 8u;
    uint32_t w[4];
    unsigned i;

    for (i = 0; i < 8; i++)
        lenbytes[i] = (unsigned char) (nbits >> (8 * i));
    md5_update(ctx, pad, ctx->fill < 56 ? 56 - ctx->fill : 120 - ctx->fill);
    md5_update(ctx, lenbytes, 8);
    w[0] = ctx->a;
    w[1] = ctx->b;
    w[2] = ctx->c;
    w[3] = ctx->d;
    for (i = 0; i < 16; i++)
        out[i] = (unsigned char) (w[i / 4] >> (8 * (i % 4)));
    for (i = 0; i < 16; i++) {
        hex[2 * i] = digits[out[i] >> 4];
        hex[2 * i + 1] = digits[out[i] & 15];
    }
    hex[32] = '\0';
}

void fx_md5(const void *data, size_t len, char hex[33])
{
    md5_ctx ctx;

    md5_init(&ctx);
    if (len > 0)
        md5_update(&ctx, data, len);
    md5_final(&ctx, hex);
}

int fx_md5_file(const char *path, char hex[33])
{
    unsigned char chunk[1 << 16];
    md5_ctx ctx;
    size_t got;
    FILE *fh;
    int st = FIDES_OK;

    if (path == NULL || hex == NULL)
        return FIDES_ERR_VALUE;
    fh = fopen(path, "rb");
    if (fh == NULL)
        return FIDES_ERR_RUNTIME;
    md5_init(&ctx);
    while ((got = fread(chunk, 1, sizeof chunk, fh)) > 0)
        md5_update(&ctx, chunk, got);
    if (ferror(fh))
        st = FIDES_ERR_RUNTIME;   /* EISDIR for a directory, EIO, ... */
    if (fclose(fh) != 0)
        st = FIDES_ERR_RUNTIME;
    if (st == FIDES_OK)
        md5_final(&ctx, hex);
    return st;
}
