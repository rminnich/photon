#ifndef PHOTON_H
#define PHOTON_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stdint.h>
#include <stddef.h>
#include <inttypes.h>

/*---------------------------------------------------------------------------*/
/* Type definitions                                                          */
/*---------------------------------------------------------------------------*/

#ifndef PHOTONFLOATTYPE
#define PHOTONFLOATTYPE double
#endif

typedef PHOTONFLOATTYPE PHOTONFLOAT;

/*---------------------------------------------------------------------------*/
/* Constants                                                                 */
/*---------------------------------------------------------------------------*/

enum {
    NPP       = 5000,
    NTASKS    = 1,
    NSM       = 37,
    NSEQ      = 1,
    LENSIN    = 90,
    LENCOS    = 4 * LENSIN
};

#define TAU0        0.100
#define RHOD0       0.300
#define RHOS0       0.500
#define MODLUS31    2147483647
#define EPSDET0     1.0e-10
#define PI0         3.1415926536

#define NPPM        (NPP - 1)
#define NTASKSM     (NTASKS - 1)
#define NSM_M1      (NSM - 1)
#define NSEQ_M1     (NSEQ - 1)
#define LENSINM     (LENSIN - 1)
#define LENCOSM     (LENCOS - 1)

/*---------------------------------------------------------------------------*/
/* Flags for printp routine                                                  */
/*---------------------------------------------------------------------------*/

#define MAIN0 0
#define MAIN1 1
#define MAINF 0xF

/*---------------------------------------------------------------------------*/
/* Structures                                                                */
/*---------------------------------------------------------------------------*/

/**
 * READONLY: Simulates a Fortran COMMON block for read-only data.
 */
typedef struct {
    PHOTONFLOAT
        x1[NSM], x2[NSM],
        y1[NSM], y2[NSM],
        delx[NSM], dely[NSM],
        enx[NSM], eny[NSM],
        sqln[NSM], rhs[NSM],
        spec1[NSM], spec2[NSM],
        sintab[LENSIN], costab[LENCOS];
    int32_t itask[2][NTASKS];
    int32_t jtask[NTASKS];
} READONLY;

/**
 * WRITEABLE: Mutable task-specific data.
 */
typedef struct {
    int32_t iseedphi;
    int32_t iseedth;
    int32_t iseedrn;
    int32_t kevent;
    int32_t seconds;
    int32_t itaske[NSM][NSM];
    int32_t itaskt[NSM][NSM];
} WRITEABLE;

/*---------------------------------------------------------------------------*/
/* Global instances (like Fortran COMMON blocks)                             */
/*---------------------------------------------------------------------------*/

extern READONLY g_readonly;
extern WRITEABLE g_writeable;

/*---------------------------------------------------------------------------*/
/* Print helpers                                                             */
/*---------------------------------------------------------------------------*/

/**
 * Print a summary of the READONLY structure.
 * Uses C11 PRI macros for safe formatting.
 */
static inline void print_readonly_summary(const READONLY *ro) {
    if (!ro) return;
    printf("READONLY summary:\n");
    printf("  x1[0] = %" PRIu64 " (bit pattern)\n",
           (uint64_t)*(const uint64_t *)&ro->x1[0]);
    printf("  LENSIN = %d, LENCOS = %d\n", LENSIN, LENCOS);
}

/**
 * Print a summary of the WRITEABLE structure.
 */
static inline void print_writeable_summary(const WRITEABLE *wr) {
    if (!wr) return;
    printf("WRITEABLE summary:\n");
    printf("  kevent = %" PRId32 "\n", wr->kevent);
    printf("  seconds = %" PRId32 "\n", wr->seconds);
}

#ifdef __cplusplus
}
#endif

#endif /* PHOTON_H */
