/* the stolt tool: post-stack time migration by Stolt's frequency-wavenumber mapping, for a constant velocity.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Stolt (1978), Geophysics 43:23-48, migration as a change
 *     of variable in the frequency-wavenumber domain, with its
 *     Jacobian.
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

#define PROG "stolt"
#define SPEC "docs/specs/time-migration-v1.md"
#define PI   3.14159265358979323846

/* the longest transform taken, so every index below fits an int. */
#define MAXLEN (INT_MAX / 8)

/* what one panel's migration, or its adjoint, needs: the lengths, the
 * transforms, the field (nx rows of nt complex numbers, a row per
 * wavenumber, so a row is one wavenumber's spectrum in time), and a
 * row to map into. */
typedef struct {
    int        n1, n2;      /* the section's samples and traces */
    int        nt, nx;      /* the padded transform's lengths */
    double     d1, d2;
    double     c;           /* half the velocity */
    cfft_plan  pt, px;
    double    *fld;         /* nx x nt complex */
    double    *row;         /* nt complex */
    double    *line;        /* nx complex */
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

/* the signed index of position k of a length-n transform. */
static int signed_of(int k, int n)
{
    return k <= n / 2 ? k : k - n;
}

/* the 2-D transform of a panel (n1 x n2, axis 1 fastest, zero-padded)
 * into fld, a row per wavenumber; fwd 1 is exp(-i ...) along both axes,
 * the forward transform, and 0 exp(+i ...), the backward. */
static int transform_in(plan *p, const double *src, int fwd)
{
    int i, j, k;

    memset(p->fld, 0, 2 * (size_t)p->nx * (size_t)p->nt * sizeof(double));
    for (j = 0; j < p->n2; j++) {
        double *r = p->fld + 2 * (size_t)j * (size_t)p->nt;

        for (i = 0; i < p->n1; i++)
            r[2 * i] = src[(size_t)j * (size_t)p->n1 + (size_t)i];
        if ((fwd ? cfft_forward(p->pt, r, 1.0) : cfft_backward(p->pt, r, 1.0)) != 0)
            return -1;
    }
    for (k = 0; k < p->nt; k++) {
        for (j = 0; j < p->nx; j++) {
            const double *f = p->fld + 2 * ((size_t)j * (size_t)p->nt + (size_t)k);

            p->line[2 * j]     = f[0];
            p->line[2 * j + 1] = f[1];
        }
        if ((fwd ? cfft_forward(p->px, p->line, 1.0)
                 : cfft_backward(p->px, p->line, 1.0)) != 0)
            return -1;
        for (j = 0; j < p->nx; j++) {
            double *f = p->fld + 2 * ((size_t)j * (size_t)p->nt + (size_t)k);

            f[0] = p->line[2 * j];
            f[1] = p->line[2 * j + 1];
        }
    }
    return 0;
}

/* the inverse of transform_in's layout: fld back along both axes in
 * the other direction, its real part, scaled, into the panel dst. */
static int transform_out(plan *p, double *dst, int fwd)
{
    double s = 1.0 / ((double)p->nt * (double)p->nx);
    int    i, j, k;

    for (k = 0; k < p->nt; k++) {
        for (j = 0; j < p->nx; j++) {
            const double *f = p->fld + 2 * ((size_t)j * (size_t)p->nt + (size_t)k);

            p->line[2 * j]     = f[0];
            p->line[2 * j + 1] = f[1];
        }
        if ((fwd ? cfft_forward(p->px, p->line, 1.0)
                 : cfft_backward(p->px, p->line, 1.0)) != 0)
            return -1;
        for (j = 0; j < p->nx; j++) {
            double *f = p->fld + 2 * ((size_t)j * (size_t)p->nt + (size_t)k);

            f[0] = p->line[2 * j];
            f[1] = p->line[2 * j + 1];
        }
    }
    for (j = 0; j < p->n2; j++) {
        double *r = p->fld + 2 * (size_t)j * (size_t)p->nt;

        if ((fwd ? cfft_forward(p->pt, r, 1.0) : cfft_backward(p->pt, r, 1.0)) != 0)
            return -1;
        for (i = 0; i < p->n1; i++)
            dst[(size_t)j * (size_t)p->n1 + (size_t)i] = s * r[2 * i];
    }
    return 0;
}

/* where output frequency index w of wavenumber index m reads the
 * input: its first tap and the four Lagrange weights times the
 * Jacobian w_tau / w, or 0 taps where it reads nothing (Nyquist, or
 * past it). */
static int taps(const plan *p, int w, int m, int *k0, double *wt)
{
    double dw  = 2.0 * PI / ((double)p->nt * p->d1);
    double dk  = p->nx > 1 ? 2.0 * PI / ((double)p->nx * p->d2) : 0.0;
    int    sw  = signed_of(w, p->nt);
    double ot  = dw * (double)sw;
    double ck  = p->c * dk * (double)signed_of(m, p->nx);
    double om, q, f, jac;
    int    lo, top = (p->nt - 1) / 2;

    if (2 * w == p->nt) return 0;
    om  = sqrt(ot * ot + ck * ck);
    if (sw < 0) om = -om;
    jac = om != 0.0 ? ot / om : 1.0;
    q   = om / dw;
    if (fabs(q) > (double)top) return 0;
    lo = (int)floor(q) - 1;
    f  = q - (double)(lo + 1);
    wt[0] = jac * (-f * (f - 1.0) * (f - 2.0) / 6.0);
    wt[1] = jac * ((f + 1.0) * (f - 1.0) * (f - 2.0) / 2.0);
    wt[2] = jac * (-(f + 1.0) * f * (f - 2.0) / 2.0);
    wt[3] = jac * ((f + 1.0) * f * (f - 1.0) / 6.0);
    *k0 = lo;
    return 4;
}

/* the change of variable along one wavenumber's row, or its adjoint:
 * out(w) = sum of weights times in(taps); a tap past +-top reads zero. */
static void map_row(const plan *p, int m, const double *src, double *dst, int adj)
{
    int top = (p->nt - 1) / 2;
    int w, t;

    memset(dst, 0, 2 * (size_t)p->nt * sizeof(double));
    for (w = 0; w < p->nt; w++) {
        double wt[4];
        int    k0, nn = taps(p, w, m, &k0, wt);

        for (t = 0; t < nn; t++) {
            int s = k0 + t, k;

            if (s > top || s < -top) continue;
            k = s < 0 ? s + p->nt : s;
            if (adj) {
                dst[2 * k]     += wt[t] * src[2 * w];
                dst[2 * k + 1] += wt[t] * src[2 * w + 1];
            } else {
                dst[2 * w]     += wt[t] * src[2 * k];
                dst[2 * w + 1] += wt[t] * src[2 * k + 1];
            }
        }
    }
}

/* migration of one panel, sec to img, or its adjoint, img to sec. the
 * operator is (1 / nt nx) E L F, F the forward transform, L the change
 * of variable (real weights) and E the backward transform; its adjoint
 * (1 / nt nx) F^H L^T E^H takes the forward transform first and the
 * backward last as well (E^H = F, F^H = E), so only L turns round. */
static int run_panel(plan *p, const double *in, double *out, int adj)
{
    int m;

    if (transform_in(p, in, 1) != 0) return -1;
    for (m = 0; m < p->nx; m++) {
        double *r = p->fld + 2 * (size_t)m * (size_t)p->nt;

        map_row(p, m, r, p->row, adj);
        memcpy(r, p->row, 2 * (size_t)p->nt * sizeof(double));
    }
    return transform_out(p, out, 0);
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
                "(%s sect. 4)\n", PROG, key, v, SPEC);
        return -1;
    }
    return (int64_t)v;
}

int gb_tool_stolt(int argc, char **argv)
{
    gb_args   a;
    gb_error  e;
    gb_file  *in   = NULL;
    gb_file  *out  = NULL;
    double   *pin  = NULL;
    double   *pout = NULL;
    plan      p;
    gb_axis   ax1, ax2;
    double    v;
    int64_t   padt, padx, nt, nx, total, panels, k;
    size_t    npan;
    int       adj, dbl;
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

    adj = gbcli_bool(&a, "adj", 0);
    if (!gbcli_has(&a, "v")) {
        rc = fail_msg("no v= names the velocity; stolt takes one constant "
                      "velocity, and phaseshift a velocity that varies with time");
        goto done;
    }
    v = gbcli_float(&a, "v", 0.0);
    if (!isfinite(v) || !(v > 0.0)) {
        char b1[GB_NUM_MAX];

        fprintf(stderr, "%s: v=%s is not a velocity; it must be finite and "
                "above zero (%s sect. 1)\n", PROG, num(b1, v), SPEC);
        rc = 1;
        goto done;
    }
    p.c = 0.5 * v;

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

    padt = pad_of(&a, "padt", 2 * (int64_t)p.n1);
    padx = pad_of(&a, "padx", (int64_t)p.n2);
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
    if (p.nx > 1 && (!isfinite(p.d2) || !(p.d2 > 0.0))) {
        rc = fail_msg("axis 2 has no positive trace spacing (d2); put d2= first");
        goto done;
    }

    total  = gb_size(in);
    npan   = (size_t)p.n1 * (size_t)p.n2;
    panels = total / (int64_t)npan;
    if ((size_t)p.nx > SIZE_MAX / (2 * sizeof(double)) / (size_t)p.nt) {
        rc = fail_msg("out of memory");
        goto done;
    }
    p.fld  = calloc(2 * (size_t)p.nx * (size_t)p.nt, sizeof(double));
    p.row  = calloc(2 * (size_t)p.nt, sizeof(double));
    p.line = calloc(2 * (size_t)p.nx, sizeof(double));
    pin    = malloc(npan * sizeof *pin);
    pout   = malloc(npan * sizeof *pout);
    p.pt   = make_cfft_plan((size_t)p.nt);
    p.px   = make_cfft_plan((size_t)p.nx);
    if (p.fld == NULL || p.row == NULL || p.line == NULL || pin == NULL ||
        pout == NULL || p.pt == NULL || p.px == NULL) {
        rc = fail_msg("out of memory");
        goto done;
    }

    if (a.verbose)
        fprintf(stderr, "%s: %lld %s of %d x %d, the transform %d x %d%s\n",
                PROG, (long long)panels, panels == 1 ? "panel" : "panels",
                p.n1, p.n2, p.nt, p.nx, adj ? ", the adjoint" : "");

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
    if (p.px != NULL) destroy_cfft_plan(p.px);
    free(p.fld);
    free(p.row);
    free(p.line);
    free(pin);
    free(pout);
    gb_close(in, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
