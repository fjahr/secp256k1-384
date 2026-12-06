/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_HASH_K384_H
#define SECP256K1_HASH_K384_H

#include <stdlib.h>
#include <stdint.h>

#include "hash.h"

/* SHA-384, HMAC-SHA-384 and the RFC 6979 generator built on it. The functions
 * mirror the SHA-256 ones in hash.h. They take the same hash_ctx argument and
 * ignore it, because the compression function of SHA-384 cannot be replaced. */

typedef struct {
    uint64_t s[8];
    unsigned char buf[128];
    uint64_t bytes;
} secp256k1_sha384;

static void secp256k1_sha384_initialize(secp256k1_sha384 *hash);
static void secp256k1_sha384_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha384 *hash, const unsigned char *data, size_t size);
static void secp256k1_sha384_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha384 *hash, unsigned char *out48);
/* Initializes a sha384 struct and writes the 96 byte string
 * SHA384(tag)||SHA384(tag) into it. */
static void secp256k1_sha384_initialize_tagged(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha384 *hash, const unsigned char *tag, size_t taglen);
static void secp256k1_sha384_clear(secp256k1_sha384 *hash);

typedef struct {
    secp256k1_sha384 inner, outer;
} secp256k1_hmac_sha384;

static void secp256k1_hmac_sha384_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha384 *hash, const unsigned char *key, size_t size);
static void secp256k1_hmac_sha384_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha384 *hash, const unsigned char *data, size_t size);
static void secp256k1_hmac_sha384_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha384 *hash, unsigned char *out48);
static void secp256k1_hmac_sha384_clear(secp256k1_hmac_sha384 *hash);

typedef struct {
    unsigned char v[48];
    unsigned char k[48];
    int retry;
} secp256k1_rfc6979_hmac_sha384;

static void secp256k1_rfc6979_hmac_sha384_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha384 *rng, const unsigned char *key, size_t keylen);
static void secp256k1_rfc6979_hmac_sha384_generate(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha384 *rng, unsigned char *out, size_t outlen);
static void secp256k1_rfc6979_hmac_sha384_finalize(secp256k1_rfc6979_hmac_sha384 *rng);
static void secp256k1_rfc6979_hmac_sha384_clear(secp256k1_rfc6979_hmac_sha384 *rng);

#endif /* SECP256K1_HASH_K384_H */
