/********************************************************************
* Description: sc_geom.c
*   Geometry and limit projection for the scurve planner.
*
*   The arc evaluation and the derivative bounds follow the tpnext
*   planner by Luca Toniolo.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifdef RTAPI
#include <rtapi_math.h>
#else
#include <math.h>
#endif
#include "sc_geom.h"
#include "sc_cbrt.h"

#define SC_TINY 1e-12
#define SC_BIG 1e30

/* share of the axis acceleration and jerk the curvature of a piece may
 * take at its speed cap: the rest is left for changing speed along it */
#define SC_CURVE_ACC 0.7
#define SC_CURVE_JERK 0.5

static double mn(double a, double b)
{
    return b < a ? b : a;
}

static double mx(double a, double b)
{
    return b > a ? b : a;
}

void scVecFromPose(sc_vec *v, EmcPose const *p)
{
    v->v[0] = p->tran.x;
    v->v[1] = p->tran.y;
    v->v[2] = p->tran.z;
    v->v[3] = p->a;
    v->v[4] = p->b;
    v->v[5] = p->c;
    v->v[6] = p->u;
    v->v[7] = p->v;
    v->v[8] = p->w;
}

void scPoseFromVec(EmcPose *p, sc_vec const *v)
{
    p->tran.x = v->v[0];
    p->tran.y = v->v[1];
    p->tran.z = v->v[2];
    p->a = v->v[3];
    p->b = v->v[4];
    p->c = v->v[5];
    p->u = v->v[6];
    p->v = v->v[7];
    p->w = v->v[8];
}

static double norm3(double const *x)
{
    return sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}

/* feed length as RS274NGC measures it: XYZ if XYZ moves, else UVW,
 * else ABC */
static double feedLength(sc_vec const *d)
{
    double l = norm3(&d->v[0]);
    if (l > 1e-9) {
        return l;
    }
    l = norm3(&d->v[6]);
    if (l > 1e-9) {
        return l;
    }
    return norm3(&d->v[3]);
}

double scGeomStretch(sc_geom const *g, double u0, double u1)
{
    double m = 1.0;
    int k, n = 16;
    if (g->type != SC_QUINTIC) {
        return 1.0;
    }
    for (k = 0; k <= n; k++) {
        sc_vec d;
        scGeomEval(g, u0 + (u1 - u0) * k / n, 0, &d, 0);
        double l = feedLength(&d);
        if (l > m) {
            m = l;
        }
    }
    /* between the samples */
    return 1.0 + (m - 1.0) * 1.05 + 1e-6;
}

int scGeomLine(sc_geom *g, EmcPose const *start, EmcPose const *end)
{
    sc_vec d;
    int i;
    g->type = SC_LINE;
    scVecFromPose(&g->p0, start);
    scVecFromPose(&g->p1, end);
    for (i = 0; i < SC_NAX; i++) {
        d.v[i] = g->p1.v[i] - g->p0.v[i];
    }
    g->L = feedLength(&d);
    if (g->L <= 1e-9) {
        return -1;
    }
    for (i = 0; i < SC_NAX; i++) {
        g->g.v[i] = d.v[i] / g->L;
    }
    return 0;
}

int scGeomArc(sc_geom *g, EmcPose const *start, EmcPose const *end,
        PmCartesian const *center, PmCartesian const *normal, int turn)
{
    PmCircle c;
    double helix;
    int i;
    g->type = SC_ARC;
    scVecFromPose(&g->p0, start);
    scVecFromPose(&g->p1, end);
    if (pmCircleInit(&c, &start->tran, &end->tran, center, normal, turn)) {
        return -1;
    }
    if (c.radius <= 1e-9 || c.angle <= 1e-9) {
        return -1;
    }
    g->center = c.center;
    g->rTan = c.rTan;
    g->rPerp = c.rPerp;
    g->rHelix = c.rHelix;
    g->radius = c.radius;
    g->spiral = c.spiral;
    g->angle = c.angle;
    pmCartMag(&c.rHelix, &helix);
    double arc = c.angle * (c.radius + 0.5 * c.spiral);
    g->L = sqrt(arc * arc + helix * helix);
    if (g->L <= 1e-9) {
        return -1;
    }
    for (i = 0; i < 3; i++) {
        g->g.v[i] = 0.0;
    }
    for (i = 3; i < SC_NAX; i++) {
        g->g.v[i] = (g->p1.v[i] - g->p0.v[i]) / g->L;
    }
    return 0;
}

void scGeomQuintic(sc_geom *g, double L, sc_vec const *p0, sc_vec const *d0,
        sc_vec const *dd0, sc_vec const *p1, sc_vec const *d1, sc_vec const *dd1)
{
    int i;
    g->type = SC_QUINTIC;
    g->L = L;
    g->p0 = *p0;
    g->p1 = *p1;
    for (i = 0; i < SC_NAX; i++) {
        double D = p1->v[i] - p0->v[i];
        double v0 = L * d0->v[i], v1 = L * d1->v[i];
        double a0 = L * L * dd0->v[i], a1 = L * L * dd1->v[i];
        g->c[0][i] = p0->v[i];
        g->c[1][i] = v0;
        g->c[2][i] = 0.5 * a0;
        g->c[3][i] = 10.0 * D - 6.0 * v0 - 4.0 * v1 - 1.5 * a0 + 0.5 * a1;
        g->c[4][i] = -15.0 * D + 8.0 * v0 + 7.0 * v1 + 1.5 * a0 - a1;
        g->c[5][i] = 6.0 * D - 3.0 * v0 - 3.0 * v1 - 0.5 * a0 + 0.5 * a1;
        g->g.v[i] = 0.0;
    }
}

void scGeomEval3(sc_geom const *g, double u, sc_vec *p, sc_vec *d1, sc_vec *d2, sc_vec *d3)
{
    int i;
    scGeomEval(g, u, p, d1, d2);
    if (!d3) {
        return;
    }
    for (i = 0; i < SC_NAX; i++) {
        d3->v[i] = 0.0;
    }
    if (u < 0.0) {
        u = 0.0;
    } else if (u > g->L) {
        u = g->L;
    }
    if (g->type == SC_QUINTIC) {
        double t = u / g->L, iL = 1.0 / g->L;
        for (i = 0; i < SC_NAX; i++) {
            d3->v[i] = (6.0 * g->c[3][i] + t * (24.0 * g->c[4][i] + t * 60.0 * g->c[5][i]))
                * iL * iL * iL;
        }
    } else if (g->type != SC_LINE) {
        double k = g->angle / g->L;
        double phi = k * u;
        double cs = cos(phi), sn = sin(phi);
        double R = g->radius;
        double r = R + g->spiral * phi / g->angle;
        double rp = g->spiral / g->angle;
        double const *rt = &g->rTan.x;
        double const *rq = &g->rPerp.x;
        for (i = 0; i < 3; i++) {
            double dir = (rt[i] * cs + rq[i] * sn) / R;
            double dirp = (-rt[i] * sn + rq[i] * cs) / R;
            d3->v[i] = k * k * k * (-3.0 * rp * dir - r * dirp);
        }
    }
}

void scGeomEval(sc_geom const *g, double u, sc_vec *p, sc_vec *d1, sc_vec *d2)
{
    int i;
    if (u < 0.0) {
        u = 0.0;
    } else if (u > g->L) {
        u = g->L;
    }
    if (g->type == SC_LINE) {
        for (i = 0; i < SC_NAX; i++) {
            if (p) {
                p->v[i] = u >= g->L ? g->p1.v[i] : g->p0.v[i] + g->g.v[i] * u;
            }
            if (d1) {
                d1->v[i] = g->g.v[i];
            }
            if (d2) {
                d2->v[i] = 0.0;
            }
        }
        return;
    }
    if (g->type == SC_QUINTIC) {
        double t = u / g->L, iL = 1.0 / g->L;
        for (i = 0; i < SC_NAX; i++) {
            double c0 = g->c[0][i], c1 = g->c[1][i], c2 = g->c[2][i];
            double c3 = g->c[3][i], c4 = g->c[4][i], c5 = g->c[5][i];
            if (p) {
                p->v[i] = c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * c5))));
            }
            if (d1) {
                d1->v[i] = (c1 + t * (2.0 * c2 + t * (3.0 * c3 + t * (4.0 * c4 + t * 5.0 * c5)))) * iL;
            }
            if (d2) {
                d2->v[i] = (2.0 * c2 + t * (6.0 * c3 + t * (12.0 * c4 + t * 20.0 * c5))) * iL * iL;
            }
        }
        return;
    }
    double k = g->angle / g->L;
    double phi = k * u;
    double cs = cos(phi), sn = sin(phi);
    double R = g->radius;
    double r = R + g->spiral * phi / g->angle;
    double rp = g->spiral / g->angle;
    double const *rt = &g->rTan.x;
    double const *rq = &g->rPerp.x;
    double const *rh = &g->rHelix.x;
    double const *ce = &g->center.x;
    for (i = 0; i < 3; i++) {
        double dir = (rt[i] * cs + rq[i] * sn) / R;
        double dirp = (-rt[i] * sn + rq[i] * cs) / R;
        if (p) {
            p->v[i] = ce[i] + r * dir + rh[i] * phi / g->angle;
        }
        if (d1) {
            d1->v[i] = k * (rp * dir + r * dirp + rh[i] / g->angle);
        }
        if (d2) {
            d2->v[i] = k * k * (2.0 * rp * dirp - r * dir);
        }
    }
    for (i = 3; i < SC_NAX; i++) {
        if (p) {
            p->v[i] = u >= g->L ? g->p1.v[i] : g->p0.v[i] + g->g.v[i] * u;
        }
        if (d1) {
            d1->v[i] = g->g.v[i];
        }
        if (d2) {
            d2->v[i] = 0.0;
        }
    }
}

/* the quintic of one axis over t in [t0, t1], as a quintic in [0, 1]:
 * the bounds of its first three derivatives by t from the hull of the
 * Bernstein coefficients of each */
static void quinticBounds(double const c[6], double t0, double t1,
        double *m1, double *m2, double *m3)
{
    static const double binom[6][6] = {
        {1, 0, 0, 0, 0, 0}, {1, 1, 0, 0, 0, 0}, {1, 2, 1, 0, 0, 0},
        {1, 3, 3, 1, 0, 0}, {1, 4, 6, 4, 1, 0}, {1, 5, 10, 10, 5, 1}};
    double d = t1 - t0, cp[6], bz[6], dk = 1.0;
    int k, m;
    for (k = 0; k < 6; k++) {
        double s = 0.0, tp = 1.0;
        for (m = k; m < 6; m++) {
            s += binom[m][k] * c[m] * tp;
            tp *= t0;
        }
        cp[k] = s * dk;
        dk *= d;
    }
    for (k = 0; k < 6; k++) {
        double s = 0.0;
        for (m = 0; m <= k; m++) {
            s += binom[k][m] / binom[5][m] * cp[m];
        }
        bz[k] = s;
    }
    *m1 = *m2 = *m3 = 0.0;
    for (k = 0; k < 5; k++) {
        *m1 = mx(*m1, fabs(5.0 * (bz[k + 1] - bz[k])));
    }
    for (k = 0; k < 4; k++) {
        *m2 = mx(*m2, fabs(20.0 * (bz[k + 2] - 2.0 * bz[k + 1] + bz[k])));
    }
    for (k = 0; k < 3; k++) {
        *m3 = mx(*m3, fabs(60.0 * (bz[k + 3] - 3.0 * bz[k + 2] + 3.0 * bz[k + 1] - bz[k])));
    }
}

void scGeomBounds(sc_geom const *g, double u0, double u1, sc_bounds *b)
{
    int i;
    b->curved = 0;
    for (i = 0; i < SC_NAX; i++) {
        b->G.v[i] = fabs(g->g.v[i]);
        b->G1.v[i] = 0.0;
        b->G2.v[i] = 0.0;
    }
    if (g->type == SC_LINE) {
        return;
    }
    if (g->type == SC_QUINTIC) {
        double t0 = mx(0.0, u0 / g->L), t1 = mn(1.0, u1 / g->L);
        double h = (t1 - t0) * g->L;
        if (h <= 0.0) {
            return;
        }
        for (i = 0; i < SC_NAX; i++) {
            double c[6], m1, m2, m3;
            int k, moves = 0;
            for (k = 0; k < 6; k++) {
                c[k] = g->c[k][i];
                moves |= k > 0 && c[k] != 0.0;
            }
            if (!moves) {
                /* an axis that stays */
                b->G.v[i] = 0.0;
                continue;
            }
            quinticBounds(c, t0, t1, &m1, &m2, &m3);
            b->G.v[i] = m1 / h;
            b->G1.v[i] = m2 / (h * h);
            b->G2.v[i] = m3 / (h * h * h);
            if (b->G1.v[i] > SC_TINY || b->G2.v[i] > SC_TINY) {
                b->curved = 1;
            }
        }
        return;
    }
    double k = g->angle / g->L;
    double R = g->radius;
    double rmax = R + mx(0.0, g->spiral);
    double rp = fabs(g->spiral / g->angle);
    double const *rt = &g->rTan.x;
    double const *rq = &g->rPerp.x;
    double const *rh = &g->rHelix.x;
    b->curved = 1;
    for (i = 0; i < 3; i++) {
        double m = sqrt(rt[i] * rt[i] + rq[i] * rq[i]) / R;
        b->G.v[i] = k * (rp * m + rmax * m + fabs(rh[i]) / g->angle);
        b->G1.v[i] = k * k * (2.0 * rp * m + rmax * m);
        b->G2.v[i] = k * k * k * (3.0 * rp * m + rmax * m);
    }
}

/* the axes the blend tolerance is measured in */
static int toleranceAxes(sc_geom const *a, sc_geom const *b)
{
    int base, i;
    for (base = 0; base < SC_NAX; base += 3) {
        for (i = base; i < base + 3; i++) {
            if (fabs(a->p1.v[i] - a->p0.v[i]) > 1e-9 || fabs(b->p1.v[i] - b->p0.v[i]) > 1e-9
                    || (a->type == SC_ARC && i < 3) || (b->type == SC_ARC && i < 3)) {
                return base;
            }
        }
    }
    return 0;
}

static double segDist2(double const *p, double const *a, double const *b, int base)
{
    double ab[3], ap[3], ab2 = 0.0, t = 0.0, d2 = 0.0;
    int i;
    for (i = 0; i < 3; i++) {
        ab[i] = b[base + i] - a[base + i];
        ap[i] = p[base + i] - a[base + i];
        ab2 += ab[i] * ab[i];
        t += ap[i] * ab[i];
    }
    t = ab2 > SC_TINY ? mn(1.0, mx(0.0, t / ab2)) : 0.0;
    for (i = 0; i < 3; i++) {
        double e = ap[i] - t * ab[i];
        d2 += e * e;
    }
    return d2;
}

#define SC_DEV_SAMPLES 16
#define SC_DEV_PATH 24
/* steps of the search for the point of a blend nearest its corner */
#define SC_DEV_GOLDEN 16

/* a leg of the corner a blend replaces, for distances to it: a segment,
 * an arc or helix measured exactly, or (arcs whose radius changes much
 * along the leg) a polyline fine enough that its chords stay well inside
 * any tolerance */
typedef struct {
    int kind;               /* 0 polyline, 1 helix */
    int n;
    double sag;             /* how far the leg can be from what is measured */
    sc_vec pts[SC_DEV_PATH + 1];
    /* helix: c + r (ex cos phi + ey sin phi) + ez kz phi, phi in
     * [phi0, phi0 + span] */
    double c[3], ex[3], ey[3], ez[3], r, kz, phi0, span;
} sc_leg;

static void legInit(sc_leg *l, sc_geom const *g, double u0, double u1, int base)
{
    int k;
    l->sag = 0.0;
    if (g->type == SC_ARC) {
        /* a chord of length c of a curve of curvature at most 1 / rmin
         * stays within c^2 / (8 rmin) of it; a helix curves less than its
         * circle */
        double rmin = g->radius + mn(0.0, g->spiral);
        double c = (u1 - u0) / SC_DEV_PATH;
        double sag = rmin > SC_TINY ? c * c / (8.0 * rmin) : c;
        /* a spiral, as a helix of its mean radius on the leg, is at most
         * the change of radius over half the leg off */
        double phi0 = g->angle * u0 / g->L, span = g->angle * (u1 - u0) / g->L;
        double dr = 0.5 * fabs(g->spiral) * span / g->angle;
        if (base == 0 && dr <= sag) {
            double const *rt = &g->rTan.x, *rp = &g->rPerp.x, *rh = &g->rHelix.x;
            double R = g->radius;
            l->kind = 1;
            l->sag = dr;
            l->r = R + g->spiral * (phi0 + 0.5 * span) / g->angle;
            l->c[0] = g->center.x;
            l->c[1] = g->center.y;
            l->c[2] = g->center.z;
            for (k = 0; k < 3; k++) {
                l->ex[k] = rt[k] / R;
                l->ey[k] = rp[k] / R;
            }
            l->ez[0] = l->ex[1] * l->ey[2] - l->ex[2] * l->ey[1];
            l->ez[1] = l->ex[2] * l->ey[0] - l->ex[0] * l->ey[2];
            l->ez[2] = l->ex[0] * l->ey[1] - l->ex[1] * l->ey[0];
            l->kz = (rh[0] * l->ez[0] + rh[1] * l->ez[1] + rh[2] * l->ez[2]) / g->angle;
            l->phi0 = phi0;
            l->span = span;
            l->n = 1;
            scGeomEval(g, u0, &l->pts[0], 0, 0);
            scGeomEval(g, u1, &l->pts[1], 0, 0);
            return;
        }
        l->sag = sag;
    }
    l->kind = 0;
    l->n = g->type == SC_LINE ? 1 : SC_DEV_PATH;
    for (k = 0; k <= l->n; k++) {
        scGeomEval(g, u0 + (u1 - u0) * k / l->n, &l->pts[k], 0, 0);
    }
}

static double ptDist2(double const *p, double const *a, int base)
{
    double d2 = 0.0;
    int i;
    for (i = 0; i < 3; i++) {
        double e = p[base + i] - a[base + i];
        d2 += e * e;
    }
    return d2;
}

/* squared distance from the point at (rho, alpha, z) in the helix frame
 * to the helix at phi, without the cancellation of the cosine form */
static double helixF(sc_leg const *l, double rho, double alpha, double z, double phi)
{
    double s = sin(0.5 * (phi - alpha)), e = rho - l->r, w = z - l->kz * phi;
    return e * e + 4.0 * l->r * rho * s * s + w * w;
}

/*
 * The distance to a helix. With the point at (rho, alpha, z) in its frame,
 * f(phi) = (rho - r)^2 + 4 r rho sin^2((phi - alpha) / 2) + (z - kz phi)^2
 * and f'(phi) / 2 = r rho sin(phi - alpha) + kz (kz phi - z), which rises
 * where r rho cos(phi - alpha) + kz^2 > 0: within thc of alpha + 2 pi m,
 * thc = acos(-kz^2 / (r rho)). So each turn has at most one minimum, the
 * root of f' there, and the others are at the ends of the leg.
 */
static double helixDist2(sc_leg const *l, double const *p, double rho, double alpha, double z)
{
    double a = l->phi0, b = l->phi0 + l->span;
    double best = mn(ptDist2(p, l->pts[0].v, 0), ptDist2(p, l->pts[1].v, 0));
    double rr = l->r * rho, k2 = l->kz * l->kz;
    int m, mlo, mhi;
    if (rr <= SC_TINY) {
        /* on the axis: only the height counts */
        if (fabs(l->kz) > SC_TINY) {
            double phi = mn(b, mx(a, z / l->kz));
            best = mn(best, helixF(l, rho, alpha, z, phi));
        }
        return best;
    }
    double thc = rr > k2 ? acos(-k2 / rr) : M_PI;
    mlo = (int)ceil((a - alpha - thc) / (2.0 * M_PI));
    mhi = (int)floor((b - alpha + thc) / (2.0 * M_PI));
    for (m = mlo; m <= mhi; m++) {
        double pm = alpha + 2.0 * M_PI * m;
        double lo = mx(a, pm - thc), hi = mn(b, pm + thc), phi;
        int it;
        if (lo >= hi) {
            continue;
        }
        double glo = rr * sin(lo - alpha) + l->kz * (l->kz * lo - z);
        double ghi = rr * sin(hi - alpha) + l->kz * (l->kz * hi - z);
        if (glo >= 0.0) {
            phi = lo;
        } else if (ghi <= 0.0) {
            phi = hi;
        } else {
            /* Newton kept inside the bracket, which halves when it would
             * leave it, from the root of f' with sin linearized; the
             * distance is stationary at the minimum, so phi need not be
             * found to the last digit: once a step is below 1e-5 the one
             * taken leaves an error of order 1e-10, and a point of the
             * helix is never nearer than its nearest point anyway */
            phi = pm + l->kz * (z - l->kz * pm) / (rr + k2);
            if (!(phi > lo && phi < hi)) {
                phi = 0.5 * (lo + hi);
            }
            for (it = 0; it < 60; it++) {
                double g = rr * sin(phi - alpha) + l->kz * (l->kz * phi - z);
                if (g > 0.0) {
                    hi = phi;
                } else {
                    lo = phi;
                }
                double dg = rr * cos(phi - alpha) + k2;
                double nx = dg > 0.0 ? phi - g / dg : 0.5 * (lo + hi);
                if (!(nx > lo && nx < hi)) {
                    nx = 0.5 * (lo + hi);
                }
                if (fabs(nx - phi) <= 1e-5) {
                    phi = nx;
                    break;
                }
                phi = nx;
            }
        }
        best = mn(best, helixF(l, rho, alpha, z, phi));
    }
    return best;
}

static double legDist2(sc_leg const *l, double const *p, int base)
{
    double best = SC_BIG;
    int m;
    if (l->kind == 1) {
        double q[3], x = 0.0, y = 0.0, z = 0.0;
        for (m = 0; m < 3; m++) {
            q[m] = p[m] - l->c[m];
            x += q[m] * l->ex[m];
            y += q[m] * l->ey[m];
            z += q[m] * l->ez[m];
        }
        double rho = sqrt(x * x + y * y), alpha = atan2(y, x);
        if (fabs(l->kz) <= 1e-12) {
            /* planar: the nearest point of the circle, if on the leg */
            double d = alpha - l->phi0;
            d -= 2.0 * M_PI * floor(d / (2.0 * M_PI));
            if (l->span >= 2.0 * M_PI || d <= l->span) {
                double e = rho - l->r;
                best = e * e + z * z;
            } else {
                best = mn(ptDist2(p, l->pts[0].v, 0), ptDist2(p, l->pts[1].v, 0));
            }
        } else {
            best = helixDist2(l, p, rho, alpha, z);
        }
    } else {
        for (m = 0; m < l->n; m++) {
            best = mn(best, segDist2(p, l->pts[m].v, l->pts[m + 1].v, base));
        }
    }
    if (l->sag > 0.0) {
        /* never less than the true distance */
        best = sqrt(best) + l->sag;
        best *= best;
    }
    return best;
}

double scBlendDeviation(sc_geom const *q, sc_geom const *a, double ua,
        sc_geom const *b, double ub)
{
    static sc_leg la, lb;
    int base = toleranceAxes(a, b);
    int k;
    double worst = 0.0;
    legInit(&la, a, ua, a->L, base);
    legInit(&lb, b, 0.0, ub, base);
    /* both ways: the blend must stay near the legs, and the corner it
     * cuts must stay near the blend; a reversal blend lies on its legs
     * all the way but can turn far short of the corner. The corner's
     * nearest sample is refined by a golden section search around it */
    sc_vec c;
    double near = SC_BIG;
    int kn = 0;
    scGeomEval(a, a->L, &c, 0, 0);
    for (k = 0; k <= SC_DEV_SAMPLES; k++) {
        sc_vec p;
        scGeomEval(q, q->L * k / SC_DEV_SAMPLES, &p, 0, 0);
        if (k > 0 && k < SC_DEV_SAMPLES) {
            double d2 = mn(legDist2(&la, p.v, base), legDist2(&lb, p.v, base));
            worst = mx(worst, d2);
        }
        double dc = ptDist2(c.v, p.v, base);
        if (dc < near) {
            near = dc;
            kn = k;
        }
    }
    {
        const double g = 0.5 * (sqrt(5.0) - 1.0);
        double lo = q->L * mx(0, kn - 1) / SC_DEV_SAMPLES;
        double hi = q->L * mn(SC_DEV_SAMPLES, kn + 1) / SC_DEV_SAMPLES;
        double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1, f2;
        sc_vec p;
        scGeomEval(q, x1, &p, 0, 0);
        f1 = ptDist2(c.v, p.v, base);
        scGeomEval(q, x2, &p, 0, 0);
        f2 = ptDist2(c.v, p.v, base);
        for (k = 0; k < SC_DEV_GOLDEN; k++) {
            if (f1 < f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - g * (hi - lo);
                scGeomEval(q, x1, &p, 0, 0);
                f1 = ptDist2(c.v, p.v, base);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + g * (hi - lo);
                scGeomEval(q, x2, &p, 0, 0);
                f2 = ptDist2(c.v, p.v, base);
            }
        }
        near = mn(near, mn(f1, f2));
    }
    worst = mx(worst, near);
    return sqrt(worst);
}

double scSpeedCapN(int n, double const *vel, double const *acc, double const *jerk,
        double const *G, double const *G1, double const *G2, double curve_scale)
{
    double V = SC_BIG, Vc = SC_BIG;
    double k = curve_scale > 0.0 && curve_scale < 1.0 ? curve_scale : 1.0;
    int i;
    for (i = 0; i < n; i++) {
        if (vel[i] > 0.0 && G[i] > SC_TINY) {
            V = mn(V, vel[i] / G[i]);
        }
        if (acc[i] > 0.0 && G1[i] > SC_TINY) {
            Vc = mn(Vc, sqrt(SC_CURVE_ACC * acc[i] / G1[i]));
        }
        if (jerk[i] > 0.0 && G2[i] > SC_TINY) {
            Vc = mn(Vc, scCbrt(SC_CURVE_JERK * jerk[i] / G2[i]));
        }
    }
    return mn(V, Vc < SC_BIG ? k * Vc : Vc);
}

double scSpeedCap(sc_axlim const *ax, sc_bounds const *b)
{
    return scSpeedCapN(SC_NAX, ax->vel, ax->acc, ax->jerk, b->G.v, b->G1.v, b->G2.v,
            ax->curve_scale);
}

void scTangentLimitsN(int n, double const *acc, double const *jerk,
        double const *Gv, double const *G1v, double const *G2v, int curved,
        double V, double *A, double *J)
{
    double a = SC_BIG, j = SC_BIG;
    int i;
    /* of the jerk the curvature leaves, two thirds for s''' P' and one
     * third for the cross term 3 s' s'' P'' */
    double fj = curved ? 2.0 / 3.0 : 1.0;
    for (i = 0; i < n; i++) {
        double G = Gv[i], G1 = G1v[i], G2 = G2v[i];
        if (acc[i] > 0.0) {
            double ra = acc[i] - V * V * G1;
            if (G > SC_TINY) {
                a = mn(a, ra / G);
            }
        }
        if (jerk[i] > 0.0) {
            double rj = jerk[i] - V * V * V * G2;
            if (G > SC_TINY) {
                j = mn(j, fj * rj / G);
            }
            if (G1 > SC_TINY && V > SC_TINY) {
                a = mn(a, (1.0 - fj) * rj / (3.0 * V * G1));
            }
        }
    }
    *A = a;
    *J = j;
}

void scTangentLimits(sc_axlim const *ax, sc_bounds const *b, double V, double *A, double *J)
{
    scTangentLimitsN(SC_NAX, ax->acc, ax->jerk, b->G.v, b->G1.v, b->G2.v, b->curved, V, A, J);
}
