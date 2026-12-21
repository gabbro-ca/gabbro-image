/* the phaseshift tool: post-stack time migration by phase shift, for a velocity that varies with time only.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Gazdag (1978), Geophysics 43:1342-1351, downward
 *     continuation by phase shift and imaging at time zero.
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

#define PROG "phaseshift"
#define SPEC "docs/specs/time-migration-v1.md"
#define PI   3.14159265358979323846

/* the longest transform taken, so every index below fits an int. */
#define MAXLEN (INT_MAX / 8)

/* what one panel's migration, or its adjoint, needs: the lengths,
 * the transforms, the field by frequency (a row of nx complex
 * numbers per frequency), the phase table of one velocity (a row of
 * nx / 2 + 1 per frequency, a wavenumber's sign not mattering), and
 * the work lines of both transforms. complex numbers are pairs of
 * doubles, as the fft takes them. */
typedef struct {
    int        n1, n2;      /* the section's samples and traces */
    int        nt, nx;      /* the padded transform's lengths */
    int        nw;          /* the frequencies continued */
    int        nk;          /* nx / 2 + 1, the wavenumbers' magnitudes */
    double     d1, d2;
    double     tabv;        /* the velocity tab holds, or -1 for none */
    const double *vel;      /* n1 interval velocities */
    cfft_plan  pt, px;
    double    *fld;         /* nw x nx complex */
    double    *tab;         /* nw x nk complex */
    double    *line;        /* nx complex */
    double    *trace;       /* nt complex */
    int       *kof;         /* each wavenumber index's magnitude index */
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

/* a block of a * b complex numbers, zeroed, or NULL when it cannot be
 * had. */
static double *cplx(int a, int b)
{
    size_t n = (size_t)a * (size_t)b;

    if (a < 0 || b < 0 || n > SIZE_MAX / (2 * sizeof(double))) return NULL;
    return calloc(n == 0 ? 1 : 2 * n, sizeof(double));
}

/* the phase of one step down, d1 in vertical two-way time, through the
 * interval velocity v, for every frequency kept and every wavenumber's
 * magnitude: exp(i w d1 sqrt(1 - (v k / 2w)^2)) where v k < 2w, zero
 * where not (the evanescent field), and at w = 0 one for k = 0 alone. */
static void phase_table(plan *p, double v)
{
    double dw = 2.0 * PI / ((double)p->nt * p->d1);
    double dk = p->nx > 1 ? 2.0 * PI / ((double)p->nx * p->d2) : 0.0;
    int    w, a;

    for (w = 0; w < p->nw; w++) {
        double  om  = dw * (double)w;
        double *row = p->tab + 2 * (size_t)w * (size_t)p->nk;

        for (a = 0; a < p->nk; a++) {
            double r = om > 0.0 ? v * dk * (double)a / (2.0 * om) : 0.0;

            if (w == 0) {
                row[2 * a]     = a == 0 ? 1.0 : 0.0;
                row[2 * a + 1] = 0.0;
            } else if (r < 1.0) {
                double ph = om * p->d1 * sqrt(1.0 - r * r);

                row[2 * a]     = cos(ph);
                row[2 * a + 1] = sin(ph);
            } else {
                row[2 * a]     = 0.0;
                row[2 * a + 1] = 0.0;
            }
        }
    }
    p->tabv = v;
}

/* the field times the phase of the step below tau_j, row by row. */
static void step_down(plan *p, int j)
{
    int w, m;

    if (p->vel[j] != p->tabv) phase_table(p, p->vel[j]);
    for (w = 0; w < p->nw; w++) {
        double       *row = p->fld + 2 * (size_t)w * (size_t)p->nx;
        const double *ph  = p->tab + 2 * (size_t)w * (size_t)p->nk;

        for (m = 0; m < p->nx; m++) {
            const double *f  = ph + 2 * p->kof[m];
            double        re = row[2 * m];
            double        im = row[2 * m + 1];

            row[2 * m]     = re * f[0] - im * f[1];
            row[2 * m + 1] = re * f[1] + im * f[0];
        }
    }
}

/* migration of one panel, sec (n1 x n2, axis 1 fastest) to img: the
 * section transformed in time and along the line, continued down a
 * sample at a time, and imaged at each as its value at time zero. */
static int migrate(plan *p, const double *sec, double *img)
{
    double s = 1.0 / ((double)p->nt * (double)p->nx);
    int    i, j, w, m;

    memset(p->fld, 0, 2 * (size_t)p->nw * (size_t)p->nx * sizeof(double));
    for (j = 0; j < p->n2; j++) {
        memset(p->trace, 0, 2 * (size_t)p->nt * sizeof(double));
        for (i = 0; i < p->n1; i++)
            p->trace[2 * i] = sec[(size_t)j * (size_t)p->n1 + (size_t)i];
        if (cfft_forward(p->pt, p->trace, 1.0) != 0) return -1;
        for (w = 0; w < p->nw; w++) {
            double *f = p->fld + 2 * ((size_t)w * (size_t)p->nx + (size_t)j);

            f[0] = p->trace[2 * w];
            f[1] = p->trace[2 * w + 1];
        }
    }
    for (w = 0; w < p->nw; w++)
        if (cfft_forward(p->px, p->fld + 2 * (size_t)w * (size_t)p->nx, 1.0) != 0)
            return -1;

    for (i = 0; i < p->n1; i++) {
        memset(p->line, 0, 2 * (size_t)p->nx * sizeof(double));
        for (w = 0; w < p->nw; w++) {
            const double *row = p->fld + 2 * (size_t)w * (size_t)p->nx;
            double        c   = w == 0 ? 1.0 : 2.0;

            for (m = 0; m < p->nx; m++) {
                p->line[2 * m]     += c * row[2 * m];
                p->line[2 * m + 1] += c * row[2 * m + 1];
            }
        }
        if (cfft_backward(p->px, p->line, 1.0) != 0) return -1;
        for (j = 0; j < p->n2; j++)
            img[(size_t)j * (size_t)p->n1 + (size_t)i] = s * p->line[2 * j];
        if (i < p->n1 - 1) step_down(p, i);
    }
    return 0;
}

/* the adjoint, img to sec: each image row taken along the line and
 * gathered up from the deepest by the same steps (Horner's rule on
 * the sum over depth), then the field returned to the line and to
 * time with the conjugate weights. */
static int model(plan *p, const double *img, double *sec)
{
    double s = 1.0 / ((double)p->nt * (double)p->nx);
    int    i, j, w, m;

    memset(p->fld, 0, 2 * (size_t)p->nw * (size_t)p->nx * sizeof(double));
    for (i = p->n1 - 1; i >= 0; i--) {
        if (i < p->n1 - 1) step_down(p, i);
        memset(p->line, 0, 2 * (size_t)p->nx * sizeof(double));
        for (j = 0; j < p->n2; j++)
            p->line[2 * j] = img[(size_t)j * (size_t)p->n1 + (size_t)i];
        if (cfft_backward(p->px, p->line, 1.0) != 0) return -1;
        for (w = 0; w < p->nw; w++) {
            double *row = p->fld + 2 * (size_t)w * (size_t)p->nx;

            for (m = 0; m < p->nx; m++) {
                row[2 * m]     += p->line[2 * m];
                row[2 * m + 1] += p->line[2 * m + 1];
            }
        }
    }
    for (w = 0; w < p->nw; w++)
        if (cfft_forward(p->px, p->fld + 2 * (size_t)w * (size_t)p->nx, 1.0) != 0)
            return -1;
    for (j = 0; j < p->n2; j++) {
        memset(p->trace, 0, 2 * (size_t)p->nt * sizeof(double));
        for (w = 0; w < p->nw; w++) {
            const double *f = p->fld + 2 * ((size_t)w * (size_t)p->nx + (size_t)j);
            double        c = w == 0 ? 1.0 : 2.0;

            p->trace[2 * w]     =  c * f[0];
            p->trace[2 * w + 1] = -c * f[1];
        }
        if (cfft_backward(p->pt, p->trace, 1.0) != 0) return -1;
        for (i = 0; i < p->n1; i++)
            sec[(size_t)j * (size_t)p->n1 + (size_t)i] = s * p->trace[2 * i];
    }
    return 0;
}

/* a padding parameter: its value, or the default when not given; -1
 * after a refusal. */
static int64_t pad_of(const gb_args *a, const char *key, int64_t def)
{
    int v;

    if (!gbcli_has(a, key)) return def;
    v = gbcli_int(a, key, 0);
    if (v < 0) {
        fprintf(stderr, "%s: %s=%d is below zero; it counts zeros added "
                "(%s sect. 2)\n", PROG, key, v, SPEC);
        return -1;
    }
    return (int64_t)v;
}

int gb_tool_phaseshift(int argc, char **argv)
{
    gb_args   a;
    gb_error  e;
    gb_file  *in   = NULL;
    gb_file  *vf   = NULL;
    gb_file  *out  = NULL;
    double   *vel  = NULL;
    double   *pin  = NULL;      /* one panel read */
    double   *pout = NULL;      /* and written */
    plan      p;
    gb_axis   ax1, ax2;
    double    vconst = 0.0, fmax = 0.0;
    int64_t   padt, padx, nt, nx, total, panels, k;
    size_t    npan;
    int       have_v, have_vel, adj, dbl, i, nwmax;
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
    if (gbcli_has(&a, "fmax")) {
        char b1[GB_NUM_MAX];

        fmax = gbcli_float(&a, "fmax", 0.0);
        if (!isfinite(fmax) || !(fmax > 0.0)) {
            fprintf(stderr, "%s: fmax=%s must be finite and above zero, a "
                    "frequency in Hz (%s sect. 2)\n", PROG, num(b1, fmax), SPEC);
            rc = 1;
            goto done;
        }
    }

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
    if (p.n1 < 1 || p.n2 < 1) {
        rc = fail_msg("the input holds nothing to migrate");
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
            fprintf(stderr, "%s: the time axis starts at o1=%s, and the section "
                    "is continued down from the surface at time zero; pad "
                    "beg1=%d first puts it there (%s sect. 1)\n", PROG,
                    num(b1, ax1.o), (int)floor(q + 0.5), SPEC);
        else
            fprintf(stderr, "%s: the time axis starts at o1=%s, and the section "
                    "is continued down from the surface at time zero; give it "
                    "a time axis from zero first (%s sect. 1)\n", PROG,
                    num(b1, ax1.o), SPEC);
        rc = 1;
        goto done;
    }

    padt = pad_of(&a, "padt", (int64_t)p.n1);
    padx = pad_of(&a, "padx", ((int64_t)p.n2 + 1) / 2);
    if (padt < 0 || padx < 0) { rc = 1; goto done; }
    nt = fast_len((int64_t)p.n1 + padt);
    nx = fast_len((int64_t)p.n2 + padx);
    if (nt < 0 || nx < 0) {
        rc = fail_msg("the padded transform is too long; a smaller padt= or "
                      "padx= shortens it");
        goto done;
    }
    p.nt = (int)nt;
    p.nx = (int)nx;
    p.nk = p.nx / 2 + 1;
    if (p.nx > 1 && (!isfinite(p.d2) || !(p.d2 > 0.0))) {
        rc = fail_msg("axis 2 has no positive trace spacing (d2); put d2= first");
        goto done;
    }

    vel = malloc((size_t)p.n1 * sizeof *vel);
    if (vel == NULL) { rc = fail_msg("out of memory"); goto done; }
    if (have_vel) {
        gb_axis     vax;
        const char *vstr = gbcli_str(&a, "vel", NULL);
        double      vnum;

        /* vel= names a file and v= a number. */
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
        vax = gb_axis_get(vf, 1);
        if (gb_size(vf) != (int64_t)vax.n || vax.n != p.n1 ||
            vax.d != ax1.d || vax.o != ax1.o) {
            rc = fail_msg("vel= must hold one trace on the input's exact time "
                          "axis (the same n1, d1 and o1)");
            goto done;
        }
        got = gb_read_reals(vf, vel, (size_t)p.n1, &e);
        if (got < (ssize_t)p.n1) {
            rc = got < 0 ? gbcli_fail(PROG, &e)
                         : fail_msg("the velocity file ended early");
            goto done;
        }
        for (i = 0; i < p.n1; i++) {
            if (!isfinite(vel[i]) || !(vel[i] > 0.0)) {
                char b1[GB_NUM_MAX];

                fprintf(stderr, "%s: vel= holds %s at sample %d, not a velocity; "
                        "each must be finite and above zero (%s sect. 1)\n",
                        PROG, num(b1, vel[i]), i + 1, SPEC);
                rc = 1;
                goto done;
            }
        }
    } else {
        for (i = 0; i < p.n1; i++) vel[i] = vconst;
    }
    p.vel  = vel;
    p.tabv = -1.0;

    nwmax = (p.nt + 1) / 2;
    p.nw  = nwmax;
    if (gbcli_has(&a, "fmax")) {
        double q = floor(fmax * (double)p.nt * p.d1) + 1.0;

        if (q < (double)nwmax) p.nw = (int)q;
    }

    total  = gb_size(in);
    npan   = (size_t)p.n1 * (size_t)p.n2;
    panels = total / (int64_t)npan;
    p.fld   = cplx(p.nw, p.nx);
    p.tab   = cplx(p.nw, p.nk);
    p.line  = cplx(1, p.nx);
    p.trace = cplx(1, p.nt);
    p.kof   = malloc((size_t)p.nx * sizeof *p.kof);
    pin     = malloc(npan * sizeof *pin);
    pout    = malloc(npan * sizeof *pout);
    p.pt    = make_cfft_plan((size_t)p.nt);
    p.px    = make_cfft_plan((size_t)p.nx);
    if (p.fld == NULL || p.tab == NULL || p.line == NULL || p.trace == NULL ||
        p.kof == NULL || pin == NULL || pout == NULL || p.pt == NULL ||
        p.px == NULL) {
        rc = fail_msg("out of memory");
        goto done;
    }
    for (i = 0; i < p.nx; i++) p.kof[i] = i <= p.nx / 2 ? i : p.nx - i;

    if (a.verbose) {
        char b1[GB_NUM_MAX];

        fprintf(stderr, "%s: %lld %s of %d x %d, the transform %d x %d, %d "
                "frequencies to %s Hz%s\n", PROG, (long long)panels,
                panels == 1 ? "panel" : "panels", p.n1, p.n2, p.nt, p.nx, p.nw,
                num(b1, (double)(p.nw - 1) / ((double)p.nt * p.d1)),
                adj ? ", the adjoint" : "");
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
        if ((adj ? model(&p, pin, pout) : migrate(&p, pin, pout)) != 0) {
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
    if (p.px != NULL) destroy_cfft_plan(p.px);
    free(p.fld);
    free(p.tab);
    free(p.line);
    free(p.trace);
    free(p.kof);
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
