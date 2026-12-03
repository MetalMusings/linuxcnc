/* Unit tests of the one dimensional profiles: every profile is simulated
 * finely and checked against its limits and its end state. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../sc_prof.h"

static int fails;

#define CHECK(c, ...) do { if (!(c)) { fails++; if (fails < 20) { \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } } while (0)

static double urand(double lo, double hi)
{
    return lo + (hi - lo) * (rand() / (double)RAND_MAX);
}

/* sample the profile and check v >= 0, |a| <= A, |j| <= J, v <= vmax */
static void checkProf(sc_prof const *p, double A, double J, double vmax, char const *what)
{
    int k, n = 2000;
    double s, v, a, j, sprev = 0.0;
    for (k = 0; k <= n; k++) {
        scProfEval(p, p->T * k / n, &s, &v, &a, &j);
        CHECK(v >= -1e-9 * (1 + vmax), "%s: v %g < 0", what, v);
        CHECK(fabs(a) <= A * (1 + 1e-9) + 1e-9, "%s: |a| %g > A %g", what, a, A);
        CHECK(fabs(j) <= J * (1 + 1e-9), "%s: |j| %g > J %g", what, j, J);
        CHECK(v <= vmax * (1 + 1e-9) + 1e-9, "%s: v %g > vmax %g", what, v, vmax);
        CHECK(s >= sprev - 1e-12, "%s: goes back", what);
        sprev = s;
    }
}

static void testRamp(void)
{
    int k;
    for (k = 0; k < 20000; k++) {
        double A = urand(10, 5000), J = urand(100, 1e6);
        double v0 = urand(0, 300), vt = urand(0, 300);
        double a0 = urand(-A, A);
        /* states that cannot avoid going below zero are not asked for */
        if (a0 < 0 && v0 - 0.5 * a0 * a0 / J < 0) {
            a0 = -sqrt(2 * v0 * J) * 0.999;
            if (a0 < -A) {
                a0 = -A;
            }
        }
        double vz = v0 + 0.5 * a0 * fabs(a0) / J;
        if (vt < vz && a0 < 0 && vt < 0) {
            continue;
        }
        sc_prof p = {0};
        p.v0 = v0;
        p.a0 = a0;
        double d = scRamp(v0, a0, vt, A, J, &p);
        double s, v, a;
        scProfEval(&p, p.T, &s, &v, &a, 0);
        CHECK(fabs(v - vt) < 1e-6 * (1 + vt), "ramp end v %g want %g", v, vt);
        CHECK(fabs(a) < 1e-6 * A, "ramp end a %g", a);
        CHECK(fabs(s - d) < 1e-9 * (1 + d), "ramp dist %g vs %g", s, d);
        checkProf(&p, A, J, fmax(fmax(v0, vt), vz) * (1 + 1e-9) + 1e-9, "ramp");
    }
}

static void testReachUp(void)
{
    int k;
    for (k = 0; k < 20000; k++) {
        double A = urand(10, 5000), J = urand(100, 1e6);
        double vb = k % 5 == 0 ? 0.0 : urand(0, 300), D = pow(10, urand(-5, 3));
        double va = scReachUp(vb, D, A, J);
        if (va - vb < 1e-7 * (1 + vb)) {
            continue;   /* below what a double tells apart */
        }
        double d = scRamp(va, 0, vb, A, J, 0);
        CHECK(fabs(d - D) < 1e-5 * D + 1e-12, "reachUp vb %g D %g: va %g covers %g", vb, D, va, d);
    }
}

static void testPlanRun(void)
{
    int k, ok = 0;
    for (k = 0; k < 20000; k++) {
        double A = urand(10, 5000), J = urand(100, 1e6);
        double vtop = urand(1, 300);
        double v0 = urand(0, vtop), v1 = urand(0, vtop);
        double a0 = k % 3 ? 0.0 : urand(-A, A);
        if (a0 < 0 && v0 - 0.5 * a0 * a0 / J < 0) {
            a0 = 0;
        }
        double D = pow(10, urand(-4, 3));
        sc_prof p;
        if (scPlanRun(v0, a0, v1, D, vtop, A, J, &p) != 0) {
            CHECK(scRamp(v0, a0, v1, A, J, 0) > D, "refused a reachable run");
            continue;
        }
        ok++;
        double s, v, a;
        scProfEval(&p, p.T, &s, &v, &a, 0);
        CHECK(fabs(s - D) < 1e-7 * (1 + D), "run covers %g of %g", s, D);
        CHECK(fabs(v - v1) < 1e-6 * (1 + v1), "run ends at %g want %g", v, v1);
        double vz = v0 + 0.5 * a0 * fabs(a0) / J;
        checkProf(&p, A, J, fmax(vtop, vz), "run");
    }
    CHECK(ok > 5000, "only %d runs planned", ok);
}

static void testReachDown(void)
{
    int k;
    for (k = 0; k < 5000; k++) {
        double A = urand(10, 5000), J = urand(100, 1e6);
        double v0 = urand(0, 300), a0 = urand(-A, A), D = pow(10, urand(-4, 3));
        if (a0 < 0 && v0 - 0.5 * a0 * a0 / J < 0) {
            a0 = 0;
        }
        double v1 = scReachDown(v0, a0, D, A, J);
        if (v1 < 0) {
            continue;
        }
        CHECK(scRamp(v0, a0, v1, A, J, 0) <= D * (1 + 1e-9) + 1e-12, "reachDown not reachable");
        if (v1 > 1e-6) {
            CHECK(scRamp(v0, a0, v1 * 0.999 - 1e-9, A, J, 0) > D, "reachDown not lowest");
        }
    }
}

/* the tracking profile ends on the target, at its speed, within the
 * limits. An accelerating target it joins with its acceleration only
 * where that keeps within the speed bounds, up to the end and ramping
 * the acceleration out after; else as if the target held its speed */
static void testTrack(void)
{
    int k, n, kept = 0, left = 0;
    for (k = 0; k < 20000; k++) {
        double A = urand(10, 5000), J = urand(100, 1e6);
        double V = urand(1, 300);
        double vmin = k % 2 ? -V : 0.0;
        double v0 = urand(vmin, V), vt = urand(vmin, V);
        double at = k % 5 < 2 ? urand(-0.5 * A, 0.5 * A) : 0.0;
        double a0 = k % 3 ? at : at + urand(-1, 1) * (A - fabs(at));
        double e = (k % 4 ? 1e-3 : 1.0) * urand(-V, V) * urand(0, 0.5);
        sc_prof p;
        scPlanTrack(v0, a0, e, vt, at, vmin, V, A, J, &p);
        double s, v, a, j;
        scProfEval(&p, p.T, &s, &v, &a, 0);
        double T = p.T, ta = p.a1;
        if (at != 0.0) {
            CHECK(ta == at || ta == 0.0, "track goes on with a %g, target %g", ta, at);
            if (ta == at) {
                kept++;
                double r = 0.5 * at * at / J;
                CHECK(at > 0 ? v + r <= V * (1 + 1e-9) + 1e-9 : v - r >= vmin * (1 + 1e-9) - 1e-9,
                        "track with the target's a %g ends at %g, past the bounds %g..%g", at, v,
                        vmin, V);
            } else {
                left++;
            }
        }
        double want = e + T * (vt + 0.5 * ta * T);
        CHECK(fabs(v - (vt + ta * T)) < 1e-6 * (1 + fabs(vt) + fabs(ta) * T),
                "track ends at %g want %g", v, vt + ta * T);
        CHECK(fabs(a - ta) < 1e-6 * A, "track end a %g want %g", a, ta);
        CHECK(fabs(s - want) < 1e-6 * (1 + fabs(e) + fabs(want)), "track ends %g off the target",
                s - want);
        double vz = v0 + 0.5 * a0 * fabs(a0) / J;
        for (n = 0; n <= 500; n++) {
            scProfEval(&p, p.T * n / 500, &s, &v, &a, &j);
            CHECK(fabs(a) <= A * (1 + 1e-9) + 1e-9, "track |a| %g > %g", a, A);
            CHECK(fabs(j) <= J * (1 + 1e-9), "track |j| %g > %g", j, J);
            CHECK(v <= fmax(V, fmax(v0, vz)) * (1 + 1e-9) + 1e-9, "track v %g > %g (at %g)", v, V, at);
            CHECK(v >= fmin(vmin, fmin(v0, vz)) * (1 + 1e-9) - 1e-9, "track v %g < %g (at %g)", v,
                    vmin, at);
        }
    }
    CHECK(kept > 1000 && left > 1000, "track kept the target's acceleration %d times, left it out %d",
            kept, left);
}

int main(void)
{
    srand(1);
    testRamp();
    testReachUp();
    testPlanRun();
    testReachDown();
    testTrack();
    printf("%s: %d failures\n", fails ? "FAIL" : "ok", fails);
    return fails != 0;
}
