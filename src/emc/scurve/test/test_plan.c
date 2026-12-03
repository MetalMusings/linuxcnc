/* Simulation test of the scurve planner: queues programs as motion would,
 * runs the executor cycle by cycle and checks the commanded axis motion
 * against the axis limits by differences of the positions, the way the
 * trajectory bench does on a running LinuxCNC. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../sc_plan.h"

#define DT 0.001
#define VMAX 200.0
#define AMAX 2000.0
#define JMAX 50000.0

static int fails;
#define CHECK(c, ...) do { if (!(c)) { fails++; if (fails < 30) { \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } } while (0)

static double urand(double lo, double hi)
{
    return lo + (hi - lo) * (rand() / (double)RAND_MAX);
}

/* ------------------------------------------------------------ programs */

typedef struct {
    int arc;
    EmcPose end;
    PmCartesian center, normal;
    int turn;
    double F, tol;
    int term;
} cmd;

#define MAXCMD 200000
static cmd prog[MAXCMD];
static int nprog;

static void line(double x, double y, double z, double F, double tol)
{
    cmd *c = &prog[nprog++];
    memset(c, 0, sizeof(*c));
    c->end.tran.x = x;
    c->end.tran.y = y;
    c->end.tran.z = z;
    c->F = F;
    c->tol = tol;
    c->term = TC_TERM_COND_PARABOLIC;
}

static void arc(double x, double y, double z, double cx, double cy, int cw, int turn, double F,
        double tol)
{
    cmd *c = &prog[nprog++];
    memset(c, 0, sizeof(*c));
    c->arc = 1;
    c->end.tran.x = x;
    c->end.tran.y = y;
    c->end.tran.z = z;
    c->center.x = cx;
    c->center.y = cy;
    c->normal.z = cw ? -1.0 : 1.0;
    c->turn = turn;
    c->F = F;
    c->tol = tol;
    c->term = TC_TERM_COND_PARABOLIC;
}

/* ------------------------------------------------------------ running */

typedef struct {
    double time;
    double rv, ra, rj;       /* largest share of the limits */
    double rf;               /* largest path speed as a share of F */
    double end_err;
    int stuck;
} result;

static int dio_count;

static void toggle(syncdio_t *d)
{
    (void)d;
    dio_count++;
}

/* feed: 1 constant, 2 random override steps, 3 a pause in the middle */
static result run(char const *name, int feed, int verbose)
{
    result r;
    sc_axlim ax;
    EmcPose start;
    int i, k, next = 0;
    double hist[4][3];
    int nh = 0;
    double scale = 1.0;
    double constF = prog[0].F;
    for (i = 1; i < nprog; i++) {
        if (prog[i].F != constF) {
            constF = 0.0;
        }
    }
    memset(&r, 0, sizeof(r));
    memset(&ax, 0, sizeof(ax));
    memset(&start, 0, sizeof(start));
    for (i = 0; i < 3; i++) {
        ax.vel[i] = VMAX;
        ax.acc[i] = AMAX;
        ax.jerk[i] = JMAX;
    }
    scReset(&start);
    scSetAxisLimits(&ax);
    scSetMaxFeedScale(2.0);
    EmcPose last = start;
    sc_cycle_in in;
    memset(&in, 0, sizeof(in));
    in.dt = DT;
    in.feed_scale = 1.0;
    in.spindles_at_speed = 1;
    in.toggle_dio = toggle;
    sc_cycle_out out;
    int moving = 0, idle = 0;
    long cyc;
    for (cyc = 0; cyc < 20000000; cyc++) {
        /* motion takes one command per cycle */
        if (next < nprog && !scQueueFull()) {
            cmd const *c = &prog[next];
            sc_move_in m;
            memset(&m, 0, sizeof(m));
            int bad;
            if (c->arc) {
                bad = scGeomArc(&m.geom, &last, &c->end, &c->center, &c->normal, c->turn);
            } else {
                bad = scGeomLine(&m.geom, &last, &c->end);
            }
            if (!bad) {
                m.id = next + 1;
                m.canon_type = 2;
                m.indexer_jnum = -1;
                m.term_cond = c->term;
                m.tolerance = c->tol;
                m.vel = c->F;
                m.ini_maxvel = VMAX;
                CHECK(scAddMove(&m) == 0, "%s: add %d", name, next);
                last = c->end;
            }
            next++;
        }
        if (feed == 2 && cyc % 250 == 0) {
            scale = urand(0.2, 1.8);
        }
        in.feed_scale = scale;
        in.pausing = feed == 3 && cyc > 400 && cyc < 900;
        scCycle(&in, &out);
        double p[3] = {out.pos.tran.x, out.pos.tran.y, out.pos.tran.z};
        if (nh >= 1 && feed == 1 && constF > 0.0) {
            double d = sqrt((p[0] - hist[0][0]) * (p[0] - hist[0][0])
                    + (p[1] - hist[0][1]) * (p[1] - hist[0][1])
                    + (p[2] - hist[0][2]) * (p[2] - hist[0][2]));
            r.rf = fmax(r.rf, d / DT / constF);
        }
        for (k = 3; k > 0; k--) {
            memcpy(hist[k], hist[k - 1], sizeof(hist[0]));
        }
        memcpy(hist[0], p, sizeof(hist[0]));
        nh++;
        if (nh >= 4) {
            for (i = 0; i < 3; i++) {
                double v = (hist[0][i] - hist[1][i]) / DT;
                double a = (hist[0][i] - 2 * hist[1][i] + hist[2][i]) / (DT * DT);
                double j = (hist[0][i] - 3 * hist[1][i] + 3 * hist[2][i] - hist[3][i]) / (DT * DT * DT);
                r.rv = fmax(r.rv, fabs(v) / VMAX);
                r.ra = fmax(r.ra, fabs(a) / AMAX);
                r.rj = fmax(r.rj, fabs(j) / JMAX);
            }
        }
        if (out.v > 0) {
            moving = 1;
            r.time += DT;
        }
        if (moving && next >= nprog && out.done) {
            if (++idle > 5) {
                break;
            }
        }
    }
    if (cyc >= 20000000) {
        r.stuck = 1;
    }
    r.end_err = fmax(fabs(out.pos.tran.x - last.tran.x),
            fmax(fabs(out.pos.tran.y - last.tran.y), fabs(out.pos.tran.z - last.tran.z)));
    if (verbose) {
        printf("%-14s feed%d %8.3f s  v %.4f a %.4f j %.4f F %.6f end %.2e%s\n", name, feed,
                r.time, r.rv, r.ra, r.rj, r.rf, r.end_err, r.stuck ? " STUCK" : "");
    }
    CHECK(!r.stuck, "%s: did not finish", name);
    CHECK(r.rv <= 1.0 + 1e-6, "%s feed%d: v %.6f", name, feed, r.rv);
    CHECK(r.ra <= 1.0 + 1e-4, "%s feed%d: a %.6f", name, feed, r.ra);
    CHECK(r.rj <= 1.0 + 1e-3, "%s feed%d: j %.6f", name, feed, r.rj);
    CHECK(r.rf <= 1.0 + 1e-9, "%s: feed %.6f of F", name, r.rf);
    CHECK(r.end_err < 1e-6, "%s: ends %.3e off", name, r.end_err);
    return r;
}

static void square(void)
{
    nprog = 0;
    line(50, 0, 0, 100, 0.05);
    line(50, 50, 0, 100, 0.05);
    line(0, 50, 0, 100, 0.05);
    line(0, 0, 0, 100, 0.05);
}

static void longLine(void)
{
    nprog = 0;
    line(400, 0, 0, 200, 0.05);
    line(0, 0, 0, 200, 0.05);
}

static void zigzag(void)
{
    int k;
    nprog = 0;
    for (k = 0; k < 20; k++) {
        line(5 * (k + 1), k % 2 == 0 ? 5 : 0, 0, 100, 0.05);
    }
    for (k = 0; k < 20; k++) {
        line(100 + 3 * (k + 1), 1.5 * (k % 2), 0, 100, 0.05);
    }
}

static void chords(double R, double chord, double F, double tol)
{
    int k, n = (int)(2 * M_PI * R / chord);
    nprog = 0;
    line(R, 0, 0, F, tol);
    for (k = 1; k <= n; k++) {
        double a = 2 * M_PI * k / n;
        line(R * cos(a), R * sin(a), 0, F, tol);
    }
}

static void spiral(void)
{
    double a = 0, r = 2;
    nprog = 0;
    line(2, 0, 0, 50, 0.005);
    while (r < 12) {
        a += 0.02 / r;
        r = 2 + 10 * a / (6 * M_PI);
        line(r * cos(a), r * sin(a), 0, 50, 0.005);
    }
}

static void arcs(void)
{
    nprog = 0;
    line(20, 0, 0, 100, 0.05);
    arc(30, 10, 0, 20, 10, 0, 0, 100, 0.05);
    line(30, 30, 0, 100, 0.05);
    arc(40, 40, 0, 40, 30, 1, 0, 100, 0.05);
    arc(50, 50, 0, 40, 50, 0, 0, 100, 0.05);
    line(80, 50, 0, 100, 0.05);
    arc(80, 50, 0, 80, 45, 1, 0, 100, 0.05);
    line(100, 50, 0, 100, 0.05);
}

static void helix(void)
{
    nprog = 0;
    line(10, 0, 0, 50, 0.05);
    arc(10, 0, -10, 0, 0, 0, 3, 50, 0.05);
    line(0, 0, -10, 50, 0.05);
}

static void randomPath(int n)
{
    int k;
    double x = 0, y = 0, z = 0;
    nprog = 0;
    for (k = 0; k < n; k++) {
        double L = pow(10, urand(-2, 1.3)), a = urand(0, 2 * M_PI);
        x += L * cos(a);
        y += L * sin(a);
        z += urand(-0.2, 0.2) * L;
        line(x, y, z, urand(5, 250), rand() % 4 ? urand(0.001, 0.2) : 0.0);
    }
}

int main(int argc, char **argv)
{
    int verbose = argc > 1;
    int f, k;
    srand(2);
    for (f = 1; f <= 3; f++) {
        square();
        run("square", f, verbose);
        longLine();
        run("long_line", f, verbose);
        zigzag();
        run("zigzag", f, verbose);
        chords(20, 0.2, 100, 0.01);
        run("circle_chords", f, verbose);
        spiral();
        run("fine_spiral", f, verbose);
        arcs();
        run("arcs", f, verbose);
        helix();
        run("helix", f, verbose);
    }
    for (k = 0; k < 20; k++) {
        char name[32];
        snprintf(name, sizeof(name), "random%d", k);
        randomPath(300);
        run(name, 1 + k % 3, verbose);
    }
    printf("%s: %d failures, %d dio\n", fails ? "FAIL" : "ok", fails, dio_count);
    return fails != 0;
}
