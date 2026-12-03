/* Tests of the blend deviation: the deviation of random corner blends
 * between lines, planar arcs and helices in any orientation against a
 * brute force distance to densely sampled legs. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../sc_geom.h"

static int fails;

static double urand(double lo, double hi)
{
    return lo + (hi - lo) * (rand() / (double)RAND_MAX);
}

static void unit(PmCartesian *v)
{
    double n;
    do {
        v->x = urand(-1, 1);
        v->y = urand(-1, 1);
        v->z = urand(-1, 1);
        n = sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
    } while (n < 0.2);
    v->x /= n;
    v->y /= n;
    v->z /= n;
}

/* a random move from start: a line, a planar arc or a helix */
static int randomMove(sc_geom *g, EmcPose const *start, EmcPose *end, int kind)
{
    *end = *start;
    if (kind == 0) {
        PmCartesian d;
        unit(&d);
        double L = urand(0.5, 20);
        end->tran.x += L * d.x;
        end->tran.y += L * d.y;
        end->tran.z += L * d.z;
        return scGeomLine(g, start, end);
    }
    PmCartesian n, a, c, e;
    unit(&n);
    unit(&a);
    /* a radius direction in the plane */
    double dn = a.x * n.x + a.y * n.y + a.z * n.z;
    a.x -= dn * n.x;
    a.y -= dn * n.y;
    a.z -= dn * n.z;
    double na = sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
    if (na < 1e-3) {
        return -1;
    }
    double r = urand(0.5, 30);
    c.x = start->tran.x - r * a.x / na;
    c.y = start->tran.y - r * a.y / na;
    c.z = start->tran.z - r * a.z / na;
    /* the end: rotate the radius by a random angle about n */
    double th = urand(0.3, 6.0);
    PmCartesian u = {a.x / na, a.y / na, a.z / na};
    PmCartesian w = {n.y * u.z - n.z * u.y, n.z * u.x - n.x * u.z, n.x * u.y - n.y * u.x};
    e.x = c.x + r * (cos(th) * u.x + sin(th) * w.x);
    e.y = c.y + r * (cos(th) * u.y + sin(th) * w.y);
    e.z = c.z + r * (cos(th) * u.z + sin(th) * w.z);
    if (kind == 2) {
        double hz = urand(-5, 5);
        e.x += hz * n.x;
        e.y += hz * n.y;
        e.z += hz * n.z;
    }
    end->tran = e;
    return scGeomArc(g, start, end, &c, &n, rand() % 4 == 0 ? 1 : 0);
}

#define DENSE 4000

static int helical(sc_geom const *g)
{
    return g->type == SC_ARC && (fabs(g->spiral) > 1e-9 || g->rHelix.x * g->rHelix.x
            + g->rHelix.y * g->rHelix.y + g->rHelix.z * g->rHelix.z > 1e-18);
}

static double rmin(sc_geom const *g)
{
    return g->type == SC_ARC ? g->radius + fmin(0.0, g->spiral) : 1e30;
}

static double brute(sc_geom const *q, sc_geom const *a, double ua, sc_geom const *b, double ub)
{
    static sc_vec pts[2 * DENSE + 2];
    int k, m, n = 0;
    double worst = 0.0;
    for (k = 0; k <= DENSE; k++) {
        scGeomEval(a, ua + (a->L - ua) * k / DENSE, &pts[n++], 0, 0);
    }
    for (k = 0; k <= DENSE; k++) {
        scGeomEval(b, ub * k / DENSE, &pts[n++], 0, 0);
    }
    for (k = 1; k < 16; k++) {
        sc_vec p;
        double best = 1e30;
        scGeomEval(q, q->L * k / 16, &p, 0, 0);
        for (m = 0; m < n; m++) {
            double dx = p.v[0] - pts[m].v[0], dy = p.v[1] - pts[m].v[1], dz = p.v[2] - pts[m].v[2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best) {
                best = d2;
            }
        }
        if (best > worst) {
            worst = best;
        }
    }
    return sqrt(worst);
}

int main(void)
{
    int t, tested = 0;
    srand(5);
    for (t = 0; t < 3000; t++) {
        EmcPose s, m, e;
        sc_geom a, b, q;
        memset(&s, 0, sizeof(s));
        if (randomMove(&a, &s, &m, rand() % 3) || randomMove(&b, &m, &e, rand() % 3)) {
            continue;
        }
        double h = urand(0.01, 0.5) * fmin(a.L, b.L);
        sc_vec p0, d0, dd0, p1, d1, dd1;
        scGeomEval(&a, a.L - h, &p0, &d0, &dd0);
        scGeomEval(&b, h, &p1, &d1, &dd1);
        scGeomQuintic(&q, 2.0 * h, &p0, &d0, &dd0, &p1, &d1, &dd1);
        double dv = scBlendDeviation(&q, &a, a.L - h, &b, h);
        double bf = brute(&q, &a, a.L - h, &b, h);
        /* the dense brute force is off by up to its own chord sagitta; a
         * helix leg may be overestimated by the sagitta of 24 chords, a
         * line or a planar arc not at all, and nothing underestimated:
         * chords are up to a sagitta from the curve, and that much is
         * added to stay above it */
        double slack = 1e-6 + 1e-4 * bf;
        double over = 0.0;
        if (helical(&a) || helical(&b)) {
            over = 2.0 * (h / 24) * (h / 24) / (8.0 * fmin(rmin(&a), rmin(&b)));
        }
        if (dv < bf - slack || dv > bf + over + slack) {
            fails++;
            if (fails < 20) {
                printf("FAIL %d: types %d %d dev %.9f brute %.9f over %.3g h %f\n", t, a.type,
                        b.type, dv, bf, over, h);
            }
        }
        tested++;
    }
    printf("%s: %d failures of %d\n", fails ? "FAIL" : "ok", fails, tested);
    return fails != 0;
}
