/*
 * photon.c  -- modernized C11 version using PRI macros
 *
 * Converted from legacy K&R-style C / Fortran-adapted source.
 *
 * Requires photon.h (matching the previously produced header).
 */

#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>
#include <stdint.h>
#include <stddef.h>
#include <errno.h>

#ifdef HAVE_RUSAGE
#include <sys/time.h>
#include <sys/resource.h>
#endif

#include "photon.h"

/* ------------------------------------------------------------------------- */
/* Globals (matching original program)                                       */
/* ------------------------------------------------------------------------- */

/* Accumulators across tasks */
int32_t itotale[NSM][NSM];
int32_t itotalt[NSM][NSM];
int32_t irowsume[NSM];
int32_t irowsumt[NSM];

/* Provide global readonly and one or more writeable instances.
 * The header declared extern READONLY g_readonly and WRITEABLE g_writeable,
 * but the original code used per-task writeables. We'll keep a small pool.
 */
READONLY g_readonly;
#define MAX_TASK_POOL 16
WRITEABLE g_writeable_pool[MAX_TASK_POOL];

/* Convenience alias for the single global writeable used in some contexts */
WRITEABLE g_writeable; /* not used for per-task; kept for compatibility */

/* ------------------------------------------------------------------------- */
/* Helper prototypes                                                         */
/* ------------------------------------------------------------------------- */

static inline int ifix(PHOTONFLOAT f);
static int32_t iran31(int32_t oldseed);

static void taskcode(int32_t jtsk, const READONLY *readonly, WRITEABLE *writeable);
static void initreadonly(READONLY *readonly);
static void initwriteable(int32_t itsk, WRITEABLE *wr);
static void getngon(PHOTONFLOAT x1[], PHOTONFLOAT y1[], PHOTONFLOAT x2[], PHOTONFLOAT y2[]);
static void prntp(int iflag, int istop, const READONLY *readonly, const WRITEABLE *wr);
static void done(int32_t nevents, PHOTONFLOAT time_sec, const READONLY *readonly);
static void stop_msg(const char *c);

/* ------------------------------------------------------------------------- */
/* Implementations                                                           */
/* ------------------------------------------------------------------------- */

/* ifix: emulate the original macro (cast to int) */
static inline int ifix(PHOTONFLOAT f) {
    return (int)f;
}

/* iran31: Park-Miller minimal standard RNG (returns 1..m_31-1) */
static int32_t iran31(int32_t oldseed) {
    /* constants */
    const int32_t a_right = 16807;
    const int32_t q_31 = 127773;
    const int32_t r_31 = 2836;
    const int32_t m_31 = 2147483647;

    int32_t hi = oldseed / q_31;
    int32_t lo = oldseed - (hi * q_31);
    int32_t seed = a_right * lo - r_31 * hi;
    if (seed < 0) seed += m_31;
    return seed;
}

/* taskcode: main per-task photon tracing logic (translated to C11) */
static void taskcode(int32_t jtsk, const READONLY *readonly, WRITEABLE *writeable) {
    /* local floating variables */
    PHOTONFLOAT dxcrnt = 0.0, dycrnt = 0.0, toffset = 0.0;
    PHOTONFLOAT xe0 = 0.0, ye0 = 0.0;
    PHOTONFLOAT exloc = 0.0, eyloc = 0.0, ex = 0.0, ey = 0.0;
    PHOTONFLOAT delxl = 0.0, delyl = 0.0;
    PHOTONFLOAT rhsl = 0.0, absdt = 0.0, scldenom = 0.0;
    PHOTONFLOAT scalephi = 0.0, scaletha = 0.0;
    PHOTONFLOAT fitsk = 0.0, fntasks = 0.0, fnplfinv = 0.0;
    PHOTONFLOAT xe = 0.0, ye = 0.0, rhse = 0.0, det = 0.0, dtinv = 0.0;
    PHOTONFLOAT xi = 0.0, yi = 0.0, x1l = 0.0, y1l = 0.0, x2l = 0.0, y2l = 0.0;
    PHOTONFLOAT sqlnl = 0.0, sqln = 0.0, ssq = 0.0, rani = 0.0;
    PHOTONFLOAT exold = 0.0, eyold = 0.0, spec1c2 = 0.0, spec2c2 = 0.0;
    PHOTONFLOAT enx = 0.0, eny = 0.0;

    int32_t itsk = 0, le0 = 0, ixphi = 0, ixth = 0;
    int32_t iphi = 0, ith = 0, idead = 0;
    int32_t li = 0, l = 0, i = 0, le = 0, ix = 0;
    int32_t timestart = 0, timeend = 0;

#ifdef HAVE_RUSAGE
    struct rusage rusage;
    if (getrusage(RUSAGE_SELF, &rusage) < 0) {
        perror("getrusage");
    } else {
        timestart = (int32_t)rusage.ru_utime.tv_sec;
    }
#endif

    itsk = jtsk;

    /* Print debug info (addresses) using %p */
    printf("in taskcode - itsk = %d\n", itsk);
    printf("readonly is %p, writeable is %p\n", (const void *)readonly, (void *)writeable);

    scldenom = 1.0 / ((PHOTONFLOAT)(MODLUS31) - 2.0);
    scalephi = (PHOTONFLOAT)(LENCOS) * scldenom;   /* LENCOS used as constant */
    scaletha = (PHOTONFLOAT)(LENSIN) * scldenom;

    fitsk = (PHOTONFLOAT)itsk;
    fntasks = (PHOTONFLOAT)(NTASKS);
    fnplfinv = 1.0f / (PHOTONFLOAT)(NPP);

    for (le0 = 0; le0 < NSM; ++le0) {
        dxcrnt = readonly->delx[le0] * fnplfinv;
        dycrnt = readonly->dely[le0] * fnplfinv;
        toffset = (fitsk + 0.5) / fntasks;
        xe0 = readonly->x1[le0] + (toffset - 1.0) * dxcrnt;
        ye0 = readonly->y1[le0] + (toffset - 1.0) * dycrnt;

        for (i = 0; i < NPP; ++i) {
            xe0 = xe0 + dxcrnt;
            ye0 = ye0 + dycrnt;
            xe = xe0;
            ye = ye0;
            le = le0;

            /* emit: advance RNG seeds for phi, theta */
            writeable->iseedphi = iran31(writeable->iseedphi);
            writeable->iseedth = iran31(writeable->iseedth);
            ixphi = writeable->iseedphi - 1;
            ixth = writeable->iseedth - 1;
            iphi = ifix((PHOTONFLOAT)ixphi * scalephi);
            ith = ifix((PHOTONFLOAT)ixth * scaletha);

            exloc = readonly->sintab[ith] * readonly->costab[iphi];
            eyloc = readonly->costab[ith];
            ex = exloc * readonly->eny[le] + eyloc * readonly->enx[le];
            ey = eyloc * readonly->eny[le] - exloc * readonly->enx[le];
            idead = 0;

            /* main loop over surfaces */
            while (!idead) {
                writeable->kevent = writeable->kevent + 1;
                rhse = ex * ye - ey * xe;
                li = le;

                for (l = 0; l < NSM; ++l) {
                    if (l != le) {
                        delxl = readonly->delx[l];
                        delyl = readonly->dely[l];
                        rhsl = readonly->rhs[l];

                        det = ex * delyl - ey * delxl;
                        absdt = fabs(det);
                        if (absdt <= EPSDET0) det = EPSDET0;
                        dtinv = 1.0 / det;
                        xi = dtinv * (delxl * rhse - ex * rhsl);
                        yi = dtinv * (delyl * rhse - ey * rhsl);

                        x1l = readonly->x1[l];
                        y1l = readonly->y1[l];
                        x2l = readonly->x2[l];
                        y2l = readonly->y2[l];
                        sqlnl = readonly->sqln[l];

                        ssq = (xi - x1l) * (xi - x1l) + (xi - x2l) * (xi - x2l)
                            + (yi - y1l) * (yi - y1l) + (yi - y2l) * (yi - y2l);
                        if (ssq <= sqlnl) {
                            li = l;
                            break;
                        }
                    }
                } /* end loop over surfaces */

                if (li != le) {
                    /* intersection found */
                    writeable->iseedrn = iran31(writeable->iseedrn);
                    ix = writeable->iseedrn - 1;
                    rani = (PHOTONFLOAT)ix * scldenom;

                    /* test for absorbed photon */
                    if (rani >= RHOS0) {
                        /* absorbed */
                        writeable->itaske[le0][li] = writeable->itaske[le0][li] + 1;
                        idead = 1;
                    } else if (rani >= RHOD0) {
                        /* specular reflection and reemit */
                        exold = ex;
                        eyold = ey;
                        xe = xi;
                        ye = yi;
                        spec1c2 = readonly->spec1[li];
                        spec2c2 = readonly->spec2[li];
                        ex = spec1c2 * exold + spec2c2 * eyold;
                        ey = spec2c2 * exold - spec1c2 * eyold;
                        le = li;
                    } else if (rani >= TAU0) {
                        /* diffusely reflected photon: randomize direction and continue */
                        xe = xi;
                        ye = yi;
                        le = li;
                        writeable->iseedphi = iran31(writeable->iseedphi);
                        writeable->iseedth = iran31(writeable->iseedth);
                        ixphi = writeable->iseedphi - 1;
                        ixth = writeable->iseedth - 1;
                        iphi = ifix((PHOTONFLOAT)ixphi * scalephi);
                        ith = ifix((PHOTONFLOAT)ixth * scaletha);
                        exloc = readonly->sintab[ith] * readonly->costab[iphi];
                        eyloc = readonly->costab[ith];
                        ex = exloc * readonly->eny[le] + eyloc * readonly->enx[le];
                        ey = eyloc * readonly->eny[le] - exloc * readonly->enx[le];
                    } else {
                        /* transmitted photon */
                        writeable->itaskt[le0][li] = writeable->itaskt[le0][li] + 1;
                        idead = 1;
                    }
                } else {
                    /* no intersection found, photon lost */
                    idead = 1;
                }
            } /* end while not idead */
        } /* end loop i */
    } /* end loop le0 */

#ifdef HAVE_RUSAGE
    if (getrusage(RUSAGE_SELF, &rusage) == 0) {
        timeend = (int32_t)rusage.ru_utime.tv_sec;
    }
#endif

    printf("total task time start %" PRId32 " end %" PRId32 " diff %" PRId32 "\n",
           timestart, timeend, timeend - timestart);
    fflush(stdout);
    writeable->seconds = timeend - timestart;

    prntp(MAIN1, itsk, readonly, writeable);
}

/* initreadonly: filled from original, adapted to modern C */
static void initreadonly(READONLY *readonly) {
    PHOTONFLOAT dxl = 0.0, dyl = 0.0, scale = 0.0;
    int32_t itsk = 0;
    int32_t j = 0, i = 0, l = 0;

    if (readonly == NULL) stop_msg("initreadonly: readonly is NULL");

    printf("initreadonly with %p\n", (void *)readonly);
    fflush(stdout);

    for (itsk = 0; itsk < NTASKS; ++itsk) {
        readonly->itask[0][itsk] = 2;
        readonly->jtask[itsk] = itsk;
    }

    getngon(readonly->x1, readonly->y1, readonly->x2, readonly->y2);

    for (j = 0; j < NSM; ++j) {
        for (i = 0; i < NSM; ++i) {
            itotale[i][j] = 0;
            itotalt[i][j] = 0;
        }
    }

    for (l = 0; l < NSM; ++l) {
        dxl = readonly->x2[l] - readonly->x1[l];
        dyl = readonly->y2[l] - readonly->y1[l];
        readonly->delx[l] = dxl;
        readonly->dely[l] = dyl;
        readonly->sqln[l] = dxl * dxl + dyl * dyl;
        scale = 1.0 / sqrt(readonly->sqln[l]);
        readonly->enx[l] = dyl * scale;
        readonly->eny[l] = -dxl * scale;
        readonly->rhs[l] = dxl * readonly->y1[l] - dyl * readonly->x1[l];
        readonly->spec1[l] = readonly->eny[l] * readonly->eny[l] - readonly->enx[l] * readonly->enx[l];
        readonly->spec2[l] = -2.0 * readonly->eny[l] * readonly->enx[l];
        irowsume[l] = 0;
        irowsumt[l] = 0;
    }

    for (i = 0; i < LENSIN; ++i) {
        readonly->sintab[i] = sin(((PHOTONFLOAT)i + 0.5) * PI0 / (2.0 * (PHOTONFLOAT)LENSIN));
    }
    for (i = 0; i < LENCOS; ++i) {
        readonly->costab[i] = cos(((PHOTONFLOAT)i + 0.5) * PI0 * 2.0 / (PHOTONFLOAT)LENCOS);
    }
}

/* initwriteable: sets seeds and zeros counters */
static void initwriteable(int32_t itsk, WRITEABLE *wr) {
    if (wr == NULL) stop_msg("initwriteable: wr is NULL");

    printf("initwriteable task %d addr %p\n", (int)itsk, (void *)wr);

    wr->iseedphi = 3 * itsk + 1;
    wr->iseedth = 3 * itsk + 2;
    wr->iseedrn = 3 * itsk + 3;

    wr->kevent = 0;
    wr->seconds = 0;

    for (int32_t j = 0; j < NSM; ++j)
        for (int32_t i = 0; i < NSM; ++i) {
            wr->itaske[i][j] = 0;
            wr->itaskt[i][j] = 0;
        }
}

/* getngon: construct polygon points */
static void getngon(PHOTONFLOAT x1[], PHOTONFLOAT y1[], PHOTONFLOAT x2[], PHOTONFLOAT y2[]) {
    int32_t ns = 0, l = 0;
    PHOTONFLOAT scale = 0.0, dr = 0.0, thl = 0.0;

    ns = NSM + 1;
    scale = 1.0;
    dr = -2.0 * 3.14159265358 / (PHOTONFLOAT)ns;

    x1[0] = scale * 1.0;
    y1[0] = scale * 0.0;
    for (l = 1; l < NSM; ++l) {
        thl = (PHOTONFLOAT)l * dr;
        x1[l] = scale * cos(thl);
        y1[l] = scale * sin(thl);
        x2[l - 1] = x1[l];
        y2[l - 1] = y1[l];
    }
    x2[NSM] = x1[0];
    y2[NSM] = y1[0];
}

/* prntp: print progress / final output depending on flag */
static void prntp(int iflag, int istop, const READONLY *readonly, const WRITEABLE *wr) {
    if (iflag == MAIN0) {
        printf("        i n i t i a l   d a t a \n");
        printf(" nseq0         = %d\n", NSEQ);
        printf(" ntasks0       = %d\n", NTASKS);
        printf(" ns0           = %d\n", NSM);
        printf(" npp0          = %d\n", NPP);
        printf(" epsdet0       = %g\n", (double)EPSDET0);
        printf(" tau0          = %g\n", (double)TAU0);
        printf(" rhod0         = %g\n", (double)RHOD0);
        printf(" rhos0         = %g\n", (double)RHOS0);
        printf(" lensin0       = %d\n", LENSIN);
        printf(" lencos0       = %d\n", LENCOS);
        printf("e n d   o f   i n i t i a l   d a t a\n");
        fflush(stdout);
        if (istop) return;
    }

    if (iflag == MAIN1) {
        int32_t itsk = istop;
        const WRITEABLE *lw = wr;
        int32_t nevents = lw->kevent;
        int32_t iesum = 0;
        int32_t itsum = 0;
        PHOTONFLOAT evperpht = 0.0;
        for (int32_t le = 0; le < NSM; ++le)
            for (int32_t li = 0; li < NSM; ++li) {
                iesum += lw->itaske[le][li];
                itsum += lw->itaskt[le][li];
            }
        int32_t itotal = iesum + itsum;
        if (itotal != 0) evperpht = (PHOTONFLOAT)nevents / (PHOTONFLOAT)itotal;

        printf(" *** final output -- itsk = %d\n", itsk);
        if (NSM < 10) {
            printf(" itaske = ");
            for (int32_t le = 0; le < NSM; ++le)
                for (int32_t li = 0; li < NSM; ++li)
                    printf("%" PRId32 " ", lw->itaske[le][li]);
            printf("\n");
        }

        if (NSM < 10 && itsum > 0) {
            printf(" itaskt = ");
            for (int32_t le = 0; le < NSM; ++le)
                for (int32_t li = 0; li < NSM; ++li)
                    printf("%" PRId32 " ", lw->itaskt[le][li]);
            printf("\n");
        }

        printf("\n");
        printf(" number of events                = %" PRId32 "\n", nevents);
        printf(" number of events/photon         = %g\n", (double)evperpht);
        printf(" number of photons absorbed      = %" PRId32 "\n", iesum);
        printf(" number of photons transmitted   = %" PRId32 "\n", itsum);
        printf(" total number of photons counted = %" PRId32 "\n", itotal);
        printf(" nevents = %" PRId32 "\n", nevents);
        if (itotal != 0)
            printf(" nev/phn = %g\n", (double)nevents / (double)itotal);
        printf(" iesum   = %" PRId32 "\n", iesum);
        printf(" itsum   = %" PRId32 "\n", itsum);
        printf(" itotal  = %" PRId32 "\n", itotal);
    }
}

/* done: summarize across all tasks and print totals */
static void done(int32_t nevents, PHOTONFLOAT time_sec, const READONLY *readonly) {
    int32_t iesum = 0, itsum = 0;
    for (int32_t le = 0; le < NSM; ++le) {
        irowsume[le] = 0;
        irowsumt[le] = 0;
        for (int32_t li = 0; li < NSM; ++li) {
            irowsume[le] += itotale[le][li];
            irowsumt[le] += itotalt[le][li];
            iesum += itotale[le][li];
            itsum += itotalt[le][li];
        }
    }
    int32_t itotal = iesum + itsum;
    PHOTONFLOAT evperpht = 0.0;
    PHOTONFLOAT perphtn = 0.0;
    if (itotal != 0) {
        evperpht = (PHOTONFLOAT)nevents / (PHOTONFLOAT)itotal;
        perphtn = time_sec / (PHOTONFLOAT)itotal;
    }

    printf(" *** final output ***\n");
    if (NSM < 100) {
        printf(" irowsume = ");
        for (int32_t le = 0; le < NSM; ++le) printf(" %" PRId32, irowsume[le]);
        printf("\n");
        if (itsum >= 1) {
            printf(" irowsumt = ");
            for (int32_t le = 0; le < NSM; ++le) printf(" %" PRId32, irowsumt[le]);
            printf("\n");
        }
    }
    if (NSM < 10) {
        printf(" itotale = ");
        for (int32_t le = 0; le < NSM; ++le)
            for (int32_t li = 0; li < NSM; ++li)
                printf(" %" PRId32, itotale[le][li]);
        printf("\n");
    }
    if (NSM < 10 && itsum > 0) {
        printf(" itotalt = ");
        for (int32_t le = 0; le < NSM; ++le)
            for (int32_t li = 0; li < NSM; ++li)
                printf(" %" PRId32, itotalt[le][li]);
        printf("\n");
    }

    printf("\n");
    printf(" number of events                = %" PRId32 "\n", nevents);
    printf(" number of events/photon         = %g\n", (double)evperpht);
    printf(" number of photons absorbed      = %" PRId32 "\n", iesum);
    printf(" number of photons transmitted   = %" PRId32 "\n", itsum);
    printf(" total number of photons counted = %" PRId32 "\n", itotal);
    printf(" CPU time (sec)                  = %g\n", (double)time_sec);
    printf(" CPU time/photon (sec)           = %g\n", (double)perphtn);
}

/* stop_msg: print message and exit */
static void stop_msg(const char *c) {
    if (c) puts(c);
    fflush(stdout);
    exit(EXIT_FAILURE);
}

/* ------------------------------------------------------------------------- */
/* main: program entry (keeps original behavior when compiled with MAIN)     */
/* ------------------------------------------------------------------------- */

int main(int argc, char *argv[]) {
    (void)argc;
    (void)argv;

    printf("RUNNING MODERNIZED C11 VERSION.\n");

    /* initialize readonly into global and use per-task writeables */
    initreadonly(&g_readonly);

    /* initialize writeable pool for NTASKS tasks */
    if (NTASKS > MAX_TASK_POOL) {
        fprintf(stderr, "NTASKS (%d) larger than MAX_TASK_POOL (%d)\n", NTASKS, MAX_TASK_POOL);
        return EXIT_FAILURE;
    }

    for (int32_t itsk = 0; itsk < NTASKS; ++itsk) {
        initwriteable(itsk, &g_writeable_pool[itsk]);
    }

    prntp(MAIN0, 0, &g_readonly, &g_writeable_pool[0]);

    for (int32_t itsk = 0; itsk < NTASKS; ++itsk) {
        int32_t jtsk = g_readonly.jtask[itsk];
        taskcode(jtsk, &g_readonly, &g_writeable_pool[itsk]);
    }

    /* accumulate totals */
    int32_t nevents = 0;
    PHOTONFLOAT time_total = 0.0;
    for (int32_t itsk = 0; itsk < NTASKS; ++itsk) {
        WRITEABLE *lw = &g_writeable_pool[itsk];
        nevents += lw->kevent;
        time_total += (PHOTONFLOAT)lw->seconds;
        for (int32_t le = 0; le < NSM; ++le)
            for (int32_t li = 0; li < NSM; ++li) {
                itotale[le][li] += lw->itaske[le][li];
                itotalt[le][li] += lw->itaskt[le][li];
            }
    }

    done(nevents, time_total, &g_readonly);

    return EXIT_SUCCESS;
}
