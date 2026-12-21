/* the kirchhoff tool: post-stack time migration by diffraction summation, for an rms velocity that may vary along the line.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Schneider (1978), Geophysics 43:49-76, the 2-D Kirchhoff
 *     integral: the half derivative, the obliquity and spreading
 *     weights, and the sum along each image point's hyperbola.
 */
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gb/file.h"
#include "fmt.h"
#include "gbcli.h"
#include "gbreal.h"
#include "gbutil.h"
#include "pocketfft/pocketfft.h"
#include "tools.h"

#define PROG "kirchhoff"
#define SPEC "docs/specs/time-migration-v1.md"
#define PI   3.14159265358979323846

/* the longest transform taken, so every index below fits an int. */
#define MAXLEN (INT_MAX / 8)

/* what one panel's migration, or its adjoint, needs. */
typedef struct {
    int        n1, n2;      /* the section's samples and traces */
    int        nt;          /* the half derivative's padded length */
    int        vpan;        /* vel holds n1 x n2 values, not n1 */
    double     d1, d2;
    double     aper;        /* the farthest midpoint summed, or -1 */
    double     cosa;        /* the cosine of the steepest dip summed */
    double     scale;       /* d2 / sqrt(2 pi) */
    const double *vel;
    cfft_plan  pt;
    double    *flt;         /* the half derivative: nt complex */
    double    *trace;       /* nt complex */
    double    *work;        /* n1 x n2, the filtered section */
} plan;

static int fail_msg(const char *msg)
{
    fprintf(stderr, "%s: %s (%s)\n", PROG, msg, SPEC);
    return 1;
}

/* a number for a message, through the header formatter: positional,
 * never an exponent. */
static const char *num(char *buf, double v)
{
    if (gb_fmt_double(buf, GB_NUM_MAX, v) < 0) snprintf(buf, GB_NUM_MAX, "?");
    return buf;
}

/* the smallest length at or above n whose only factors are 2, 3 and 5,
 * or -1 past MAXLEN. */
static int64_t fast_len(int64_t n)
{
    int64_t m;

    if (n < 1) n = 1;
    for (m = n; m <= MAXLEN; m++) {
        int64_t r = m;

        while (r % 2 == 0) r /= 2;
        while (r % 3 == 0) r /= 3;
        while (r % 5 == 0) r /= 5;
        if (r == 1) return m;
    }
    return -1;
}

/* the half derivative (-i w)^(1/2), sqrt(|w|) at a phase of 45 degrees
 * signed against w, with forward transforms exp(-i w t): the phase
 * that undoes a line source's in data that phaseshift models; zero at
 * Nyquist, which has no sign. the scale 1 / nt of the round trip is
 * folded in. */
static void half_derivative(plan *p)
{
    double dw = 2.0 * PI / ((double)p->nt * p->d1);
    double c  = sqrt(0.5) / (double)p->nt;
    int    k;

    for (k = 0; k < p->nt; k++) {
        int    m = k <= p->nt / 2 ? k : k - p->nt;
        double a = sqrt(fabs(dw * (double)m));

        if (2 * k == p->nt) {
            p->flt[2 * k]     = 0.0;
            p->flt[2 * k + 1] = 0.0;
            continue;
        }
        p->flt[2 * k]     = c * a;
        p->flt[2 * k + 1] = m > 0 ? -c * a : (m < 0 ? c * a : 0.0);
    }
}

/* trace j of src (n1 samples, axis 1 fastest) through the half
 * derivative, or its adjoint (the conjugate), into dst. */
static int filter_trace(plan *p, const double *src, double *dst, int adj)
{
    int i, k;

    memset(p->trace, 0, 2 * (size_t)p->nt * sizeof(double));
    for (i = 0; i < p->n1; i++) p->trace[2 * i] = src[i];
    if (cfft_forward(p->pt, p->trace, 1.0) != 0) return -1;
    for (k = 0; k < p->nt; k++) {
        double fr = p->flt[2 * k];
        double fi = adj ? -p->flt[2 * k + 1] : p->flt[2 * k + 1];
        double re = p->trace[2 * k];
        double im = p->trace[2 * k + 1];

        p->trace[2 * k]     = re * fr - im * fi;
        p->trace[2 * k + 1] = re * fi + im * fr;
    }
    if (cfft_backward(p->pt, p->trace, 1.0) != 0) return -1;
    for (i = 0; i < p->n1; i++) dst[i] = p->trace[2 * i];
    return 0;
}

/* the velocity at sample i of output trace j. */
static double vel_at(const plan *p, int i, int j)
{
    return p->vpan ? p->vel[(size_t)j * (size_t)p->n1 + (size_t)i] : p->vel[i];
}

/* the sum, or its adjoint: for each output trace j0 and each input
 * trace j within the aperture, each image time tau0 reads the
 * filtered trace at t = sqrt(tau0^2 + 4 dx^2 / v^2), linearly
 * interpolated, weighted by (tau0 / t) 2 / (v sqrt(t)) d2 / sqrt(2 pi).
 * the adjoint spreads each image sample to the same places with the
 * same weights. */
static void sum_along(plan *p, double *img, double *flt, int adj)
{
    double tmax = p->d1 * (double)(p->n1 - 1);
    int    j0, j, i;

    for (j0 = 0; j0 < p->n2; j0++) {
        double *mo   = img + (size_t)j0 * (size_t)p->n1;
        double  vmax = 0.0;

        /* a trace whose nearest time, 2 |dx| / v at the fastest v of
         * this output trace, is past the record adds nothing. */
        for (i = 0; i < p->n1; i++)
            if (vel_at(p, i, j0) > vmax) vmax = vel_at(p, i, j0);
        for (j = 0; j < p->n2; j++) {
            double  dx = p->d2 * (double)(j - j0);
            double *tr = flt + (size_t)j * (size_t)p->n1;

            if (p->aper >= 0.0 && fabs(dx) > p->aper) continue;
            if (2.0 * fabs(dx) / vmax > tmax) continue;
            for (i = 1; i < p->n1; i++) {
                double tau = p->d1 * (double)i;
                double v   = vel_at(p, i, j0);
                double h   = 2.0 * dx / v;
                double t   = sqrt(tau * tau + h * h);
                double q, f, w;
                int    k;

                if (t > tmax) continue;
                if (tau < p->cosa * t) continue;
                w = p->scale * (tau / t) * 2.0 / (v * sqrt(t));
                q = t / p->d1;
                k = (int)q;
                if (k > p->n1 - 2) k = p->n1 - 2;
                f = q - (double)k;
                if (adj) {
                    tr[k]     += w * (1.0 - f) * mo[i];
                    tr[k + 1] += w * f * mo[i];
                } else {
                    mo[i] += w * ((1.0 - f) * tr[k] + f * tr[k + 1]);
                }
            }
        }
    }
}

/* migration of one panel, sec to img; or its adjoint, img to sec. */
static int run_panel(plan *p, const double *in, double *out, int adj)
{
    size_t npan = (size_t)p->n1 * (size_t)p->n2;
    int    j;

    memset(out, 0, npan * sizeof(double));
    if (!adj) {
        for (j = 0; j < p->n2; j++) {
            size_t at = (size_t)j * (size_t)p->n1;

            if (filter_trace(p, in + at, p->work + at, 0) != 0) return -1;
        }
        sum_along(p, out, p->work, 0);
        return 0;
    }
    memset(p->work, 0, npan * sizeof(double));
    memcpy(out, in, npan * sizeof(double));
    sum_along(p, out, p->work, 1);
    for (j = 0; j < p->n2; j++) {
        size_t at = (size_t)j * (size_t)p->n1;

        if (filter_trace(p, p->work + at, out + at, 1) != 0) return -1;
    }
    return 0;
}

int gb_tool_kirchhoff(int argc, char **argv)
{
    gb_args   a;
    gb_error  e;
    gb_file  *in   = NULL;
    gb_file  *vf   = NULL;
    gb_file  *out  = NULL;
    double   *vel  = NULL;
    double   *pin  = NULL;
    double   *pout = NULL;
    plan      p;
    gb_axis   ax1, ax2;
    double    vconst = 0.0, angle = 90.0;
    int64_t   nt, total, panels, k;
    size_t    npan, nvel;
    int       have_v, have_vel, adj, dbl;
    ssize_t   got;
    int       rc = 0;

    memset(&p, 0, sizeof p);
    gb_error_clear(&e);
    if (gbcli_parse(&a, gb_tool_find(PROG), argc, argv, &e) != 0) {
        gbcli_free(&a);
        return gbcli_fail(PROG, &e);
    }
    if (a.describe) {
        gbcli_describe(gb_tool_find(PROG));
        gbcli_free(&a);
        return 0;
    }
    if (a.version) {
        printf("%s %s\n", PROG, GB_VERSION);
        gbcli_free(&a);
        return 0;
    }
    if (gbcli_wants_usage(&a, argc)) {
        gbcli_usage(gb_tool_find(PROG), a.help);
        rc = a.help ? 0 : 1;
        gbcli_free(&a);
        return rc;
    }

    adj      = gbcli_bool(&a, "adj", 0);
    have_v   = gbcli_has(&a, "v");
    have_vel = gbcli_has(&a, "vel");
    p.aper   = -1.0;
    if (have_v && have_vel) {
        rc = fail_msg("v= and vel= say the velocity twice; use one");
        goto done;
    }
    if (!have_v && !have_vel) {
        rc = fail_msg("no v= or vel= names a velocity");
        goto done;
    }
    if (have_v) {
        char b1[GB_NUM_MAX];

        vconst = gbcli_float(&a, "v", 0.0);
        if (!isfinite(vconst) || !(vconst > 0.0)) {
            fprintf(stderr, "%s: v=%s is not a velocity; it must be finite "
                    "and above zero (%s sect. 1)\n", PROG, num(b1, vconst), SPEC);
            rc = 1;
            goto done;
        }
    }
    if (gbcli_has(&a, "aperture")) {
        char b1[GB_NUM_MAX];

        p.aper = gbcli_float(&a, "aperture", 0.0);
        if (!isfinite(p.aper) || p.aper < 0.0) {
            fprintf(stderr, "%s: aperture=%s must be finite and not below "
                    "zero, a distance along the line (%s sect. 3)\n", PROG,
                    num(b1, p.aper), SPEC);
            rc = 1;
            goto done;
        }
    }
    if (gbcli_has(&a, "angle")) {
        char b1[GB_NUM_MAX];

        angle = gbcli_float(&a, "angle", 90.0);
        if (!isfinite(angle) || !(angle > 0.0) || angle > 90.0) {
            fprintf(stderr, "%s: angle=%s must be above 0 and at most 90, "
                    "the steepest dip in degrees (%s sect. 3)\n", PROG,
                    num(b1, angle), SPEC);
            rc = 1;
            goto done;
        }
    }
    p.cosa = angle >= 90.0 ? 0.0 : cos(angle * PI / 180.0);

    in = gb_open_read(gbcli_input(&a, 0), &e);
    if (in == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gb_real_kind(in) == GB_REAL_NONE) {
        rc = gb_refuse_type(PROG, in, NULL, GB_REAL_TAKES);
        goto done;
    }
    dbl  = gb_real_kind(in) == GB_REAL_DOUBLE;
    ax1  = gb_axis_get(in, 1);
    ax2  = gb_axis_get(in, 2);
    p.n1 = ax1.n;
    p.n2 = gb_ndim(in) >= 2 ? ax2.n : 1;
    p.d1 = ax1.d;
    p.d2 = ax2.d;
    if (p.n1 < 2 || p.n2 < 1) {
        rc = fail_msg("the input needs two time samples or more to migrate");
        goto done;
    }
    if (!isfinite(p.d1) || !(p.d1 > 0.0)) {
        rc = fail_msg("axis 1 has no positive sampling interval (d1); put d1= first");
        goto done;
    }
    if (ax1.o != 0.0) {
        char   b1[GB_NUM_MAX];
        double q = ax1.o / p.d1;

        if (ax1.o > 0.0 && fabs(q - floor(q + 0.5)) < 1e-6 && q < 1e9)
            fprintf(stderr, "%s: the time axis starts at o1=%s, and the image "
                    "is in time from zero; pad beg1=%d first puts it there "
                    "(%s sect. 1)\n", PROG, num(b1, ax1.o),
                    (int)floor(q + 0.5), SPEC);
        else
            fprintf(stderr, "%s: the time axis starts at o1=%s, and the image "
                    "is in time from zero; give it a time axis from zero "
                    "first (%s sect. 1)\n", PROG, num(b1, ax1.o), SPEC);
        rc = 1;
        goto done;
    }
    if (p.n2 > 1 && (!isfinite(p.d2) || !(p.d2 > 0.0))) {
        rc = fail_msg("axis 2 has no positive trace spacing (d2); put d2= first");
        goto done;
    }
    if (p.n2 == 1) p.d2 = isfinite(p.d2) && p.d2 > 0.0 ? p.d2 : 1.0;
    p.scale = p.d2 / sqrt(2.0 * PI);

    npan = (size_t)p.n1 * (size_t)p.n2;
    nvel = (size_t)p.n1;
    if (have_vel) {
        gb_axis     vx1, vx2;
        const char *vstr = gbcli_str(&a, "vel", NULL);
        double      vnum;
        size_t      n;

        if (gb_parse_double(vstr, &vnum)) {
            fprintf(stderr, "%s: vel=%s is a number, and vel= names a velocity "
                    "file; a constant velocity is v=%s (%s sect. 1)\n",
                    PROG, vstr, vstr, SPEC);
            rc = 1;
            goto done;
        }
        vf = gb_open_read(vstr, &e);
        if (vf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        if (gb_real_kind(vf) == GB_REAL_NONE) {
            rc = gb_refuse_type(PROG, vf, NULL,
                                "the velocity file must be float or double");
            goto done;
        }
        if (gb_real_kind(vf) == GB_REAL_DOUBLE) dbl = 1;
        vx1 = gb_axis_get(vf, 1);
        vx2 = gb_axis_get(vf, 2);
        if (vx1.n != p.n1 || vx1.d != ax1.d || vx1.o != ax1.o) {
            rc = fail_msg("vel= must be on the input's exact time axis (the "
                          "same n1, d1 and o1)");
            goto done;
        }
        if (gb_size(vf) == (int64_t)p.n1) {
            p.vpan = 0;
        } else if (gb_size(vf) == (int64_t)npan && p.n2 > 1 &&
                   vx2.n == p.n2 && vx2.d == ax2.d && vx2.o == ax2.o) {
            p.vpan = 1;
            nvel   = npan;
        } else {
            rc = fail_msg("vel= must hold one trace, or a panel on the input's "
                          "exact axes 1 and 2 (the same n, d and o)");
            goto done;
        }
        vel = malloc(nvel * sizeof *vel);
        if (vel == NULL) { rc = fail_msg("out of memory"); goto done; }
        got = gb_read_reals(vf, vel, nvel, &e);
        if (got < (ssize_t)nvel) {
            rc = got < 0 ? gbcli_fail(PROG, &e)
                         : fail_msg("the velocity file ended early");
            goto done;
        }
        for (n = 0; n < nvel; n++) {
            if (!isfinite(vel[n]) || !(vel[n] > 0.0)) {
                char b1[GB_NUM_MAX];

                fprintf(stderr, "%s: vel= holds %s at sample %lld, not a "
                        "velocity; each must be finite and above zero (%s "
                        "sect. 1)\n", PROG, num(b1, vel[n]),
                        (long long)(n % (size_t)p.n1) + 1, SPEC);
                rc = 1;
                goto done;
            }
        }
    } else {
        size_t n;

        vel = malloc(nvel * sizeof *vel);
        if (vel == NULL) { rc = fail_msg("out of memory"); goto done; }
        for (n = 0; n < nvel; n++) vel[n] = vconst;
    }
    p.vel = vel;

    nt = fast_len(2 * (int64_t)p.n1);
    if (nt < 0) {
        rc = fail_msg("the trace is too long to filter");
        goto done;
    }
    p.nt    = (int)nt;
    total   = gb_size(in);
    panels  = total / (int64_t)npan;
    p.flt   = calloc(2 * (size_t)p.nt, sizeof(double));
    p.trace = calloc(2 * (size_t)p.nt, sizeof(double));
    p.work  = malloc(npan * sizeof(double));
    pin     = malloc(npan * sizeof *pin);
    pout    = malloc(npan * sizeof *pout);
    p.pt    = make_cfft_plan((size_t)p.nt);
    if (p.flt == NULL || p.trace == NULL || p.work == NULL || pin == NULL ||
        pout == NULL || p.pt == NULL) {
        rc = fail_msg("out of memory");
        goto done;
    }
    half_derivative(&p);

    if (a.verbose) {
        char b1[GB_NUM_MAX], b2[GB_NUM_MAX];

        fprintf(stderr, "%s: %lld %s of %d x %d, aperture %s, dips to %s "
                "degrees%s\n", PROG, (long long)panels,
                panels == 1 ? "panel" : "panels", p.n1, p.n2,
                p.aper < 0.0 ? "the whole line" : num(b1, p.aper),
                num(b2, angle), adj ? ", the adjoint" : "");
    }

    out = gbcli_open_output(&a, 1, &e);
    if (out == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gbcli_stamp(out, gb_tool_find(PROG), &a, 1, &e) != 0 ||
        gb_copy_meta(in, out, &e) != 0 ||
        (dbl && gb_format_set(out, GB_NATIVE_DOUBLE, &e) != 0)) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    for (k = 0; k < panels; k++) {
        got = gb_read_reals(in, pin, npan, &e);
        if (got < 0) { rc = gbcli_fail(PROG, &e); goto done; }
        if (got < (ssize_t)npan) {
            rc = fail_msg("the input ended early");
            goto done;
        }
        if (run_panel(&p, pin, pout, adj) != 0) {
            rc = fail_msg("the transform failed for want of memory");
            goto done;
        }
        if (gb_write_reals(out, pout, npan, &e) < 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }

done:
    if (p.pt != NULL) destroy_cfft_plan(p.pt);
    free(p.flt);
    free(p.trace);
    free(p.work);
    free(pin);
    free(pout);
    free(vel);
    gb_close(in, &e);
    gb_close(vf, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
