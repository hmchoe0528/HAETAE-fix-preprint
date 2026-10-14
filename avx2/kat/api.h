// Compatibility names for the v1.1.2 KAT generator on the 2024 source tree.
#ifndef HAETAE_KAT_COMPAT_API_H
#define HAETAE_KAT_COMPAT_API_H
#include "params.h"
#include "sign.h"
#define HAETAE_SEEDBYTES SEEDBYTES
#define HAETAE_CRYPTO_PUBLICKEYBYTES CRYPTO_PUBLICKEYBYTES
#define HAETAE_CRYPTO_SECRETKEYBYTES CRYPTO_SECRETKEYBYTES
#define HAETAE_CRYPTO_BYTES CRYPTO_BYTES
#define HAETAE_L L
#undef CRYPTO_ALGNAME
#if HAETAE_MODE == 2
#define CRYPTO_ALGNAME "haetae_mode2"
#elif HAETAE_MODE == 3
#define CRYPTO_ALGNAME "haetae_mode3"
#else
#define CRYPTO_ALGNAME "haetae_mode5"
#endif
#define HAETAE_CRYPTO_ALGNAME CRYPTO_ALGNAME
#endif
