/* Regression tests for bugs found in review: each drives the planner
 * through sc_plan.h the way motion does and checks the axis motion by
 * differences of positions against the limits, and where it ends.
 *
 *  1 a pause, feed 0 or abort during the final deceleration
 *  2 a short reverse within one run, then forwards
 *  3 the override lowered while running back and slowing down
 *  4 a blended move queued with the motion at rest in the last move
 *  5 the spindle index in the first cycle after it is asked for
 *  6 a pause while a thread waits for the index
 *  7 a rigid tap with a spindle that reverses faster than Z can follow
 *  8 blends between long helices take bounded time
 *  9 a line back over itself keeps its blends within the tolerance
 * 10 a thread follows a spindle with ripple in its speed without chasing
 *    it, and one that slows down mid-thread without falling behind
 * 11 a thread blended into a taper keeps the taper's limits in the blend
 * 12 a rigid tap behind an accelerating spindle keeps to the speed bound
 * 13 a tap or thread after a dwell waits for the index again
 * 22 a circle in short chords runs through them at the feed
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "emc/scurve/sc_plan.h"

#define DT 0.001

static int failures;

#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("FAIL %s:%d: ", __FILE__, __LINE__); \
    printf(__VA_ARGS__); printf("\n"); } } while (0)

/* largest v, a, j over the limits, from positions every DT */
typedef struct {
    double h[4][3];
    int n;
    double V, A, J, rv, ra, rj;
} lim;

static void limInit(lim *l, double V, double A, double J)
{
    memset(l, 0, sizeof(*l));
    l->V = V;
    l->A = A;
    l->J = J;
}

static void limStep(lim *l, EmcPose const *p)
{
    int i;
    memmove(l->h[1], l->h[0], sizeof(l->h[0]) * 3);
    l->h[0][0] = p->tran.x;
    l->h[0][1] = p->tran.y;
    l->h[0][2] = p->tran.z;
    if (++l->n < 4) {
        return;
    }
    for (i = 0; i < 3; i++) {
        double (*h)[3] = l->h;
        l->rv = fmax(l->rv, fabs(h[0][i] - h[1][i]) / DT / l->V);
        l->ra = fmax(l->ra, fabs(h[0][i] - 2 * h[1][i] + h[2][i]) / (DT * DT) / l->A);
        l->rj = fmax(l->rj, fabs(h[0][i] - 3 * h[1][i] + 3 * h[2][i] - h[3][i]) / (DT * DT * DT) / l->J);
    }
}

static int limOk(lim const *l)
{
    return l->rv <= 1.0 + 1e-6 && l->ra <= 1.0 + 1e-4 && l->rj <= 1.0 + 1e-3;
}

static void setup(double V, double A, double J, EmcPose const *start)
{
    sc_axlim ax;
    int i;
    memset(&ax, 0, sizeof(ax));
    for (i = 0; i < 3; i++) {
        ax.vel[i] = V;
        ax.acc[i] = A;
        ax.jerk[i] = J;
    }
    scReset(start);
    scSetAxisLimits(&ax);
    scSetMaxFeedScale(2.0);
}

static void line(EmcPose *p, double x, double y, double z, int id, double F, double tol)
{
    EmcPose e = *p;
    sc_move_in m;
    e.tran.x = x;
    e.tran.y = y;
    e.tran.z = z;
    memset(&m, 0, sizeof(m));
    scGeomLine(&m.geom, p, &e);
    m.id = id;
    m.canon_type = 2;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.tolerance = tol;
    m.vel = F;
    m.ini_maxvel = 200;
    CHECK(scAddMove(&m) == 0, "add move %d", id);
    *p = e;
}

static void cycleIn(sc_cycle_in *in)
{
    memset(in, 0, sizeof(*in));
    in->dt = DT;
    in->feed_scale = 1.0;
    in->spindles_at_speed = 1;
}

/* 1: a stop asked for at any cycle of the final deceleration */
static void testStopInDecel(void)
{
    int k, mode, bad = 0;
    for (mode = 0; mode < 3; mode++) {
        for (k = 850; k < 1100; k++) {
            EmcPose p;
            sc_cycle_in in;
            sc_cycle_out out;
            lim l;
            int c;
            memset(&p, 0, sizeof(p));
            setup(200, 2000, 50000, &p);
            line(&p, 100, 0, 0, 1, 100, 0.0);
            cycleIn(&in);
            limInit(&l, 200, 2000, 50000);
            for (c = 0; c < 4000; c++) {
                if (c >= k) {
                    if (mode == 0) {
                        in.pausing = 1;
                    } else if (mode == 1) {
                        in.feed_scale = 0.0;
                    } else {
                        in.aborting = 1;
                    }
                }
                scCycle(&in, &out);
                limStep(&l, &out.pos);
                if (out.abort_done || (out.v == 0.0 && c > k + 5)) {
                    break;
                }
            }
            if (!limOk(&l) || out.pos.tran.x > 100.0 + 1e-9) {
                if (!bad) {
                    printf("stop mode %d at %d: v %.4f a %.4f j %.4f x %.6f\n", mode, k, l.rv, l.ra,
                            l.rj, out.pos.tran.x);
                }
                bad++;
            }
        }
    }
    CHECK(bad == 0, "a stop in the final deceleration: %d of 750 over the limits", bad);
}

/* 2: back a little within one run, then forwards again to the end */
static void testShortReverse(void)
{
    EmcPose p;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    int c, phase = 0, i;
    memset(&p, 0, sizeof(p));
    setup(200, 2000, 50000, &p);
    for (i = 1; i <= 3; i++) {
        line(&p, 10.0 * i, 0, 0, i, 20, 0.01);
    }
    cycleIn(&in);
    memset(&out, 0, sizeof(out));
    limInit(&l, 200, 2000, 50000);
    for (c = 0; c < 20000; c++) {
        double x = out.pos.tran.x;
        if (phase == 0 && x >= 25) {
            phase = 1;
        }
        if (phase == 1) {
            in.pausing = 1;
            if (out.v == 0 && out.a == 0 && scSetReverse(1) == 0) {
                phase = 2;
                in.pausing = 0;
            }
        }
        if (phase == 2 && x <= 5) {
            phase = 3;
        }
        if (phase == 3) {
            in.pausing = 1;
            if (out.v == 0 && out.a == 0 && scSetReverse(0) == 0) {
                phase = 4;
                in.pausing = 0;
            }
        }
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        if (phase == 4 && out.done) {
            break;
        }
    }
    CHECK(phase == 4 && fabs(out.pos.tran.x - 30) < 1e-9, "short reverse: phase %d, ends at %.6f",
            phase, out.pos.tran.x);
    CHECK(limOk(&l), "short reverse: v %.4f a %.4f j %.4f", l.rv, l.ra, l.rj);
}

/* 3: the override lowered at any cycle while running back towards a blend */
static void testReverseOverride(void)
{
    int k, bad = 0;
    for (k = 50; k < 700; k += 3) {
        EmcPose p;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        int c, phase = 0, trev = 0;
        memset(&p, 0, sizeof(p));
        setup(200, 2000, 50000, &p);
        /* 1 mm: round a right angle at 100 mm/s a blend within 0.5 mm
         * is slower than stopping, and the corner would be a stop */
        line(&p, 60, 0, 0, 1, 100, 1.0);
        line(&p, 60, 60, 0, 2, 100, 1.0);
        cycleIn(&in);
        memset(&out, 0, sizeof(out));
        limInit(&l, 200, 2000, 50000);
        for (c = 0; c < 20000; c++) {
            if (phase == 0 && out.pos.tran.y >= 45) {
                phase = 1;
            }
            if (phase == 1) {
                in.pausing = 1;
                if (out.v == 0 && out.a == 0 && scSetReverse(1) == 0) {
                    phase = 2;
                    in.pausing = 0;
                    trev = c;
                }
            }
            if (phase == 2 && c - trev >= k) {
                in.feed_scale = 0.3;
            }
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            if (phase == 2 && c - trev > 10 && out.v == 0.0 && out.a == 0.0) {
                /* back at the start */
                break;
            }
        }
        if (!limOk(&l) || hypot(out.pos.tran.x, out.pos.tran.y) > 1e-9) {
            if (!bad) {
                printf("reverse override at %d: v %.4f a %.4f j %.4f, at %.4f %.4f\n", k, l.rv, l.ra,
                        l.rj, out.pos.tran.x, out.pos.tran.y);
            }
            bad++;
        }
    }
    CHECK(bad == 0, "override lowered running back: %d over the limits or off the start", bad);
}

/* 4: a blended move arrives while the motion stands in the last move,
 * running back or forwards again; then the program runs to its end */
static void testBlendAtRest(void)
{
    int fwd, t;
    double tols[2] = {2.0, 0.0};
    for (fwd = 0; fwd < 2; fwd++) {
        for (t = 0; t < 2; t++) {
            EmcPose p, prev;
            sc_cycle_in in;
            sc_cycle_out out;
            lim l;
            int c, phase = 0;
            double step = 0.0;
            memset(&p, 0, sizeof(p));
            setup(200, 2000, 50000, &p);
            line(&p, 100, 0, 0, 1, 50, tols[t]);
            cycleIn(&in);
            memset(&out, 0, sizeof(out));
            limInit(&l, 200, 2000, 50000);
            prev = out.pos;
            for (c = 0; c < 20000; c++) {
                if (phase == 0 && out.pos.tran.x >= 97) {
                    phase = 1;
                    in.pausing = 1;
                }
                if (phase == 1 && c > 5 && out.v == 0 && out.a == 0) {
                    CHECK(scSetReverse(1) == 0, "blend at rest: reverse");
                    if (fwd) {
                        CHECK(scSetReverse(0) == 0, "blend at rest: forward");
                    }
                    phase = 2;
                } else if (phase == 2) {
                    line(&p, 100, 100, 0, 2, 50, tols[t]);
                    phase = 3;
                } else if (phase == 3 && c > 200 && !fwd) {
                    /* forwards to the end */
                    if (out.v == 0 && out.a == 0) {
                        in.pausing = 1;
                        if (scSetReverse(0) == 0) {
                            phase = 4;
                        }
                    }
                } else if (phase == 3 && fwd) {
                    phase = 4;
                }
                if (phase == 4) {
                    in.pausing = 0;
                }
                scCycle(&in, &out);
                limStep(&l, &out.pos);
                if (phase >= 2 && phase <= 3 && in.pausing) {
                    step = fmax(step, hypot(out.pos.tran.x - prev.tran.x, out.pos.tran.y - prev.tran.y));
                }
                prev = out.pos;
                if (phase == 4 && out.done) {
                    break;
                }
            }
            CHECK(step < 1e-9, "blend at rest (forwards %d, tolerance %g): steps %.4f at rest", fwd,
                    tols[t], step);
            CHECK(limOk(&l), "blend at rest (forwards %d, tolerance %g): v %.4f a %.4f j %.4f", fwd,
                    tols[t], l.rv, l.ra, l.rj);
            CHECK(phase == 4 && fabs(out.pos.tran.x - 100) < 1e-9 && fabs(out.pos.tran.y - 100) < 1e-9,
                    "blend at rest (forwards %d, tolerance %g): ends at %.4f %.4f", fwd, tols[t],
                    out.pos.tran.x, out.pos.tran.y);
        }
    }
}

/* a simulated spindle: speed limited in its rate of change, an index that
 * resets the count, optional encoder counts */
static struct {
    double cmd, speed, pos, rate, counts;
    int index_req, armed, delay, at_rev;
    int late, clear_next;   /* the request cleared a cycle after the reset, as motion does */
} sp;

static double spRevs(int s)
{
    (void)s;
    return sp.counts > 0 ? floor(sp.pos * sp.counts) / sp.counts : sp.pos;
}

static int spIndexPending(int s)
{
    (void)s;
    return sp.index_req;
}

static void spRequestIndex(int s)
{
    (void)s;
    sp.index_req = 1;
    sp.armed = sp.delay;
}

static void spScale(int s, double f)
{
    (void)s;
    sp.cmd *= f;
}

static void spStep(void)
{
    double dv = sp.cmd - sp.speed, m = sp.rate * DT, old = sp.pos;
    if (sp.clear_next) {
        sp.clear_next = 0;
        sp.index_req = 0;
    }
    sp.speed += dv > m ? m : dv < -m ? -m : dv;
    sp.pos += sp.speed * DT;
    if (!sp.index_req || sp.clear_next) {
        return;
    }
    if (sp.at_rev) {
        /* at the next whole revolution, a cycle or two after the request */
        if (sp.armed++ >= 2 && floor(sp.pos) != floor(old)) {
            sp.pos -= floor(sp.pos);
            sp.index_req = 0;
        }
    } else if (--sp.armed <= 0) {
        /* so many cycles after the request */
        sp.pos = 0.004;
        if (sp.late) {
            sp.clear_next = 1;
        } else {
            sp.index_req = 0;
        }
    }
}

static void spindleIn(sc_cycle_in *in)
{
    cycleIn(in);
    in->spindle_revs = spRevs;
    in->index_pending = spIndexPending;
    in->request_index = spRequestIndex;
    in->scale_spindle = spScale;
}

/* a G33 or G33.1 from Z0 to Z-20; returns the cycles it took, or -1 */
static long syncMove(int tap, double pitch, double V, double A, double J, double pause_from,
        double pause_s, lim *l, double *zmin, double *zmax)
{
    EmcPose top, bot;
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    long c, t_req = -1;
    memset(&top, 0, sizeof(top));
    bot = top;
    bot.tran.z = -20;
    setup(V, A, J, &top);
    memset(&m, 0, sizeof(m));
    scGeomLine(&m.geom, &top, &bot);
    m.id = 1;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.ini_maxvel = V;
    m.sync = TC_SYNC_POSITION;
    m.uu_per_rev = pitch;
    m.atspeed = 1;
    if (tap) {
        m.kind = SC_MOVE_TAP;
        m.tap_scale = 1;
    }
    CHECK(scAddMove(&m) == 0, "add sync move");
    spindleIn(&in);
    limInit(l, V, A, J);
    *zmin = *zmax = 0.0;
    for (c = 0; c < 400000; c++) {
        spStep();
        if (t_req < 0 && sp.index_req) {
            t_req = c;
        }
        in.pausing = pause_s > 0 && t_req >= 0 && c >= t_req + pause_from
            && c < t_req + pause_from + (long)(pause_s / DT);
        scCycle(&in, &out);
        limStep(l, &out.pos);
        *zmin = fmin(*zmin, out.pos.tran.z);
        *zmax = fmax(*zmax, out.pos.tran.z);
        if (out.done && c > 10) {
            return c;
        }
    }
    return -1;
}

/* 5: the index in the first cycle after the request, with any count before */
static void testIndexFirstCycle(void)
{
    int tap, k;
    double revs0[2] = {500.3, -500.3};
    for (tap = 0; tap < 2; tap++) {
        for (k = 0; k < 2; k++) {
            lim l;
            double zmin, zmax;
            memset(&sp, 0, sizeof(sp));
            sp.cmd = sp.speed = 10;
            sp.rate = 1e9;
            sp.pos = revs0[k];
            sp.delay = 1;
            long c = syncMove(tap, 1.0, 100, 1000, 50000, 0, 0, &l, &zmin, &zmax);
            CHECK(c > 0, "index in the first cycle (tap %d, count %g): did not finish", tap, revs0[k]);
            CHECK(limOk(&l) && zmin > -20.5 && zmax < 0.5 && l.rv < 0.3,
                    "index in the first cycle (tap %d, count %g): v %.4f a %.4f j %.4f, Z %.3f..%.3f",
                    tap, revs0[k], l.rv, l.ra, l.rj, zmin, zmax);
        }
    }
}

/* the index in the first cycle after the request, the request cleared a
 * cycle after the count reset, as motion clears index-enable after the
 * planner has run: the reset went into the speed history as a spindle
 * turning backwards fast, and the thread started late */
static void testIndexLateClear(void)
{
    int late;
    long start[2] = {-1, -1};
    for (late = 0; late < 2; late++) {
        EmcPose top, bot;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        long c;
        memset(&top, 0, sizeof(top));
        bot = top;
        bot.tran.z = -20;
        memset(&sp, 0, sizeof(sp));
        sp.cmd = sp.speed = 10;
        sp.rate = 1e9;
        sp.pos = 500.3;
        sp.delay = 1;
        sp.late = late;
        setup(100, 1000, 50000, &top);
        memset(&m, 0, sizeof(m));
        scGeomLine(&m.geom, &top, &bot);
        m.id = 1;
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.ini_maxvel = 100;
        m.sync = TC_SYNC_POSITION;
        m.uu_per_rev = 1.0;
        m.atspeed = 1;
        CHECK(scAddMove(&m) == 0, "add thread");
        spindleIn(&in);
        for (c = 0; c < 2000 && start[late] < 0; c++) {
            spStep();
            scCycle(&in, &out);
            if (out.pos.tran.z < -1e-6) {
                start[late] = c;
            }
        }
    }
    CHECK(start[0] >= 0 && start[1] >= 0 && labs(start[1] - start[0]) <= 1,
            "index request cleared a cycle late: the thread starts at cycle %ld, not %ld",
            start[1], start[0]);
}

/* 6: a feed hold while a thread or tap waits for the index; it starts at
 * the index all the same, as with stock tp */
static void testPauseIndexWait(void)
{
    int tap, k;
    double holds[3] = {0.0, 0.5, 3.0};
    for (tap = 0; tap < 2; tap++) {
        for (k = 0; k < 3; k++) {
            lim l;
            double zmin, zmax;
            memset(&sp, 0, sizeof(sp));
            sp.cmd = sp.speed = 10;
            sp.rate = 1e9;
            sp.pos = 500.3;
            sp.at_rev = 1;
            long c = syncMove(tap, 1.0, 100, 1000, 50000, 5, holds[k], &l, &zmin, &zmax);
            CHECK(c > 0, "hold while waiting for the index (tap %d, %g s): did not finish", tap, holds[k]);
            CHECK(limOk(&l) && zmin > -20.5 && zmax < 0.5 && l.rv < 0.3,
                    "hold while waiting for the index (tap %d, %g s): v %.4f a %.4f j %.4f, Z %.3f..%.3f",
                    tap, holds[k], l.rv, l.ra, l.rj, zmin, zmax);
        }
    }
}

/* 7: rigid taps where the spindle reverses faster than Z may accelerate */
static void testFastSpindleTap(void)
{
    static const double cs[][6] = {
        /* rev/s, pitch, spindle rev/s^2, Z v, a, j */
        {10, 1.5, 250, 100, 500, 20000},
        {10, 1.5, 250, 100, 300, 20000},
        {10, 2.0, 400, 100, 500, 20000},
    };
    unsigned k;
    for (k = 0; k < sizeof(cs) / sizeof(cs[0]); k++) {
        lim l;
        double zmin, zmax;
        memset(&sp, 0, sizeof(sp));
        sp.cmd = sp.speed = cs[k][0];
        sp.rate = cs[k][2];
        sp.at_rev = 1;
        long c = syncMove(1, cs[k][1], cs[k][3], cs[k][4], cs[k][5], 0, 0, &l, &zmin, &zmax);
        CHECK(c > 0, "fast spindle tap %u: did not finish", k);
        CHECK(limOk(&l) && zmin > -22 && zmax < 2, "fast spindle tap %u: v %.4f a %.4f j %.4f, Z %.3f..%.3f",
                k, l.rv, l.ra, l.rj, zmin, zmax);
    }
}

/* 8: queueing a helix after one of many turns takes no longer than after
 * one of a few */
static double helixAdd(int turns)
{
    EmcPose s, e, e2;
    PmCartesian c = {0, 0, 0}, n = {0, 0, 1};
    sc_move_in m;
    struct timespec a, b;
    memset(&s, 0, sizeof(s));
    s.tran.x = 10;
    setup(200, 2000, 50000, &s);
    e = s;
    e.tran.z = -turns;
    memset(&m, 0, sizeof(m));
    CHECK(scGeomArc(&m.geom, &s, &e, &c, &n, turns) == 0, "helix");
    m.id = 1;
    m.canon_type = 3;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.tolerance = 0.05;
    m.vel = 50;
    m.ini_maxvel = 200;
    CHECK(scAddMove(&m) == 0, "add helix");
    e2 = e;
    e2.tran.z = e.tran.z - turns;
    memset(&m, 0, sizeof(m));
    CHECK(scGeomArc(&m.geom, &e, &e2, &c, &n, turns) == 0, "helix 2");
    m.id = 2;
    m.canon_type = 3;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.tolerance = 0.05;
    m.vel = 50;
    m.ini_maxvel = 200;
    clock_gettime(CLOCK_MONOTONIC, &a);
    CHECK(scAddMove(&m) == 0, "add helix 2");
    clock_gettime(CLOCK_MONOTONIC, &b);
    return (b.tv_sec - a.tv_sec) * 1e6 + (b.tv_nsec - a.tv_nsec) * 1e-3;
}

static void testHelixBlendTime(void)
{
    double t10 = 1e9, t1000 = 1e9;
    int k;
    for (k = 0; k < 5; k++) {
        t10 = fmin(t10, helixAdd(10));
        t1000 = fmin(t1000, helixAdd(1000));
    }
    CHECK(t1000 < 3.0 * t10 + 50.0, "helix blend: %.0f us after 1000 turns, %.0f us after 10", t1000, t10);
}

/* 9: a line straight back over itself (long_line): the blend must reach
 * the far end within the tolerance, not turn short of it on the line */
static void testReversal(void)
{
    double tol;
    for (tol = 0.05; tol < 2.0; tol *= 4.0) {
        EmcPose p;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        int c;
        double xmax = 0.0;
        memset(&p, 0, sizeof(p));
        setup(400, 1500, 100000, &p);
        line(&p, 400, 0, 0, 1, 200, tol);
        line(&p, 0, 0, 0, 2, 200, tol);
        line(&p, 0, 0.001, 0, 3, 200, tol);
        cycleIn(&in);
        limInit(&l, 400, 1500, 100000);
        for (c = 0; c < 20000; c++) {
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            xmax = fmax(xmax, out.pos.tran.x);
            if (c > 10 && !scIsMoving() && out.v == 0.0) {
                break;
            }
        }
        CHECK(xmax >= 400.0 - tol, "reversal with tolerance %g turns at x %.4f", tol, xmax);
        CHECK(limOk(&l), "reversal over the limits: v %.4f a %.4f j %.4f", l.rv, l.ra, l.rj);
        CHECK(fabs(out.pos.tran.x) < 1e-9, "reversal ends at x %.6f", out.pos.tran.x);
    }
}

/* a G33 of pitch 1.5 from Z0 to Z-20 behind a spindle of rps whose speed
 * ripples by r at 30 and 57 Hz, counted 4000 a revolution, and drops by
 * drop at rate from Z-8; returns the peak to peak error of Z against the
 * counted spindle between Z-3 and Z-17 */
static double threadFollow(double rps, double r, double drop, double rate, lim *l)
{
    EmcPose top, bot;
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    long c;
    double emin = 1e9, emax = -1e9, base = rps;
    int synced = 0;
    memset(&sp, 0, sizeof(sp));
    sp.cmd = sp.speed = rps;
    sp.rate = 1e9;
    sp.at_rev = 1;
    sp.counts = 4000;
    memset(&top, 0, sizeof(top));
    bot = top;
    bot.tran.z = -20;
    setup(50, 1000, 20000, &top);
    memset(&m, 0, sizeof(m));
    scGeomLine(&m.geom, &top, &bot);
    m.id = 1;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.ini_maxvel = 50;
    m.sync = TC_SYNC_POSITION;
    m.uu_per_rev = 1.5;
    m.atspeed = 1;
    CHECK(scAddMove(&m) == 0, "add thread");
    spindleIn(&in);
    limInit(l, 50, 1000, 20000);
    memset(&out, 0, sizeof(out));
    for (c = 0; c < 400000; c++) {
        double t = c * DT;
        if (synced && out.pos.tran.z < -8 && drop > 0) {
            base = fmax(rps * (1 - drop), base - rate * DT);
        }
        sp.cmd = sp.speed = base * (1 + r * sin(2 * M_PI * 30 * t) + r * sin(2 * M_PI * 57 * t + 1));
        spStep();
        scCycle(&in, &out);
        limStep(l, &out.pos);
        if (!sp.index_req && out.pos.tran.z < -0.01) {
            synced = 1;
        }
        if (synced && out.pos.tran.z < -3 && out.pos.tran.z > -17) {
            double e = out.pos.tran.z + 1.5 * spRevs(0);
            emin = fmin(emin, e);
            emax = fmax(emax, e);
        }
        if (out.done && c > 10) {
            return emax - emin;
        }
    }
    return -1;
}

/* 10: the speed a thread follows is the spindle's over a longer span while
 * it is steady: over 10 ms the counts of a lathe's encoder and its
 * spindle's ripple had the motion replan to a new speed every cycle,
 * 10-17 um peak to peak along the thread on the machine. 3 % ripple here
 * gave 8.9 um so, 4.0 um now */
static void testThreadRipple(void)
{
    lim l;
    double e = threadFollow(2.6, 0.03, 0, 0, &l);
    CHECK(e > 0 && e < 6e-3 && limOk(&l), "thread behind a rippling spindle: %.2f um peak to peak, "
            "v %.4f a %.4f j %.4f", e * 1e3, l.rv, l.ra, l.rj);
    /* slowing down 20 % at 100 rev/s^2 the speed is the short span's:
     * 22 um before, 47 um with the longer span throughout */
    e = threadFollow(10, 0, 0.2, 100, &l);
    CHECK(e > 0 && e < 30e-3 && limOk(&l), "thread behind a slowing spindle: %.2f um peak to peak, "
            "v %.4f a %.4f j %.4f", e * 1e3, l.rv, l.ra, l.rj);
}

/* 11: G33 Z-5..-25 blended into a synchronized taper to X2 Z-30: the
 * tracking planned in the line with the line's jerk took the blend, whose
 * jerk the curvature lowers, up to 3 % over the axis jerk (sync fuzz
 * seeds 129, 1721, 2255, 3 of 3000). The first case at its own start
 * position is seed 2255, 1.031 so */
static void testThreadIntoTaper(void)
{
    static const double cs[][4] = {
        /* rev/s, pitch, encoder counts, spindle position at the start */
        {12.471264063134447, 0.6801500772964908, 400, 0.35964007226733496},
        {3.3302786957147896, 2.4765248054063527, 400, 0.23029290429795762},
    };
    unsigned k;
    int ph;
    for (k = 0; k < sizeof(cs) / sizeof(cs[0]); k++) {
        for (ph = 0; ph < 8; ph++) {
            EmcPose p0, top, bot, bot2, out3;
            sc_move_in m;
            sc_cycle_in in;
            sc_cycle_out out;
            lim l;
            long c;
            int done = 0;
            memset(&p0, 0, sizeof(p0));
            p0.tran.z = 10;
            top = bot = bot2 = out3 = p0;
            top.tran.z = -5;
            bot.tran.z = -25;
            bot2.tran.x = 2;
            bot2.tran.z = -30;
            out3.tran.x = 10;
            out3.tran.z = -5;
            memset(&sp, 0, sizeof(sp));
            sp.cmd = sp.speed = cs[k][0];
            sp.rate = 1e9;
            sp.at_rev = 1;
            sp.counts = cs[k][2];
            sp.pos = fmod(cs[k][3] + ph / 8.0, 1.0);
            sp.delay = 2;
            setup(200, 2000, 50000, &p0);
            memset(&m, 0, sizeof(m));
            scGeomLine(&m.geom, &p0, &top);
            m.id = 1;
            m.canon_type = 2;
            m.indexer_jnum = -1;
            m.term_cond = TC_TERM_COND_PARABOLIC;
            m.tolerance = 0.01;
            m.vel = 100;
            m.ini_maxvel = 200;
            CHECK(scAddMove(&m) == 0, "add approach");
            scGeomLine(&m.geom, &top, &bot);
            m.id = 2;
            m.vel = 0;
            m.sync = TC_SYNC_POSITION;
            m.uu_per_rev = cs[k][1];
            m.atspeed = 1;
            CHECK(scAddMove(&m) == 0, "add thread");
            scGeomLine(&m.geom, &bot, &bot2);
            m.id = 3;
            m.atspeed = 0;
            CHECK(scAddMove(&m) == 0, "add taper");
            scGeomLine(&m.geom, &bot2, &out3);
            m.id = 4;
            m.vel = 100;
            m.sync = TC_SYNC_NONE;
            m.uu_per_rev = 0;
            CHECK(scAddMove(&m) == 0, "add retract");
            spindleIn(&in);
            limInit(&l, 200, 2000, 50000);
            for (c = 0; c < 100000 && !done; c++) {
                spStep();
                scCycle(&in, &out);
                limStep(&l, &out.pos);
                done = out.done && c > 10;
            }
            CHECK(done && limOk(&l), "thread into a taper (%g rev/s, pitch %g, %g counts, from %g rev): "
                    "v %.4f a %.4f j %.4f%s", cs[k][0], cs[k][1], cs[k][2], fmod(cs[k][3] + ph / 8.0, 1.0),
                    l.rv, l.ra, l.rj,
                    done ? "" : ", did not finish");
        }
    }
}

/* a thread Z-5..-25 on into a long taper to X5 Z-45: the blend at the
 * corner holds the motion back, and the taper, which allows more, has to
 * catch up with the spindle again. A plan made under the blend's speed
 * bound went on at that speed through the taper, the spindle being right
 * where it had been expected, and the taper fell behind by millimetres.
 * Nor may the motion stop at the corner, where the spindle turns on: a
 * stop judged quicker than the blend (blendPays) left a ring in the thread
 * and, with a real spindle's ripple, up to 8 mm to catch up after. */
static void testThreadCatchUp(void)
{
    static const double cs[][3] = {
        /* rev/s, pitch, encoder counts */
        {12.56, 2.28, 4096},
        {7.28, 2.73, 4000},
        {23.57, 1.63, 0},
    };
    unsigned k;
    for (k = 0; k < sizeof(cs) / sizeof(cs[0]); k++) {
        EmcPose p0, top, bot, bot2, out3;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        long c;
        int done = 0, nref = 0;
        double ref = 0.0, dev = 0.0, pitch = cs[k][1], vcorner = 1e9;
        memset(&p0, 0, sizeof(p0));
        p0.tran.z = 10;
        top = bot = bot2 = out3 = p0;
        top.tran.z = -5;
        bot.tran.z = -25;
        bot2.tran.x = 5;
        bot2.tran.z = -45;
        out3.tran.x = 10;
        out3.tran.z = -5;
        memset(&sp, 0, sizeof(sp));
        sp.cmd = sp.speed = cs[k][0];
        sp.rate = 1e9;
        sp.at_rev = 1;
        sp.counts = cs[k][2];
        sp.pos = 0.3;
        setup(200, 2000, 50000, &p0);
        memset(&m, 0, sizeof(m));
        scGeomLine(&m.geom, &p0, &top);
        m.id = 1;
        m.canon_type = 2;
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.tolerance = 0.01;
        m.vel = 100;
        m.ini_maxvel = 200;
        CHECK(scAddMove(&m) == 0, "add approach");
        scGeomLine(&m.geom, &top, &bot);
        m.id = 2;
        m.vel = 0;
        m.sync = TC_SYNC_POSITION;
        m.uu_per_rev = pitch;
        m.atspeed = 1;
        CHECK(scAddMove(&m) == 0, "add thread");
        scGeomLine(&m.geom, &bot, &bot2);
        m.id = 3;
        m.atspeed = 0;
        CHECK(scAddMove(&m) == 0, "add taper");
        scGeomLine(&m.geom, &bot2, &out3);
        m.id = 4;
        m.vel = 100;
        m.sync = TC_SYNC_NONE;
        m.uu_per_rev = 0;
        CHECK(scAddMove(&m) == 0, "add retract");
        spindleIn(&in);
        limInit(&l, 200, 2000, 50000);
        for (c = 0; c < 100000 && !done; c++) {
            spStep();
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            done = out.done && c > 10;
            /* the distance along the path less the spindle's turns: the
             * same through the thread and the taper when they follow it;
             * the spindle counts on from its index without a reset */
            double x = out.pos.tran.x, z = out.pos.tran.z;
            if ((out.id == 2 && z < -23) || (out.id == 3 && hypot(x, z + 25) < 2)) {
                vcorner = fmin(vcorner, out.v);
            }
            if (out.id == 2 && z < -10 && z > -20) {
                ref += (-5 - z) - sp.pos * pitch;
                nref++;
            } else if (out.id == 3 && nref) {
                double s = 20 + hypot(x, z + 25);
                if (s > 28 && s < 35) {
                    dev = fmax(dev, fabs(s - sp.pos * pitch - ref / nref));
                }
            }
        }
        CHECK(done && limOk(&l) && nref && dev < 0.01,
                "thread catching up in a taper (%g rev/s, pitch %g): off the thread's phase by %.4f, "
                "v %.4f a %.4f j %.4f%s", cs[k][0], pitch, dev, l.rv, l.ra, l.rj,
                done ? "" : ", did not finish");
        CHECK(vcorner > 1.0, "thread into a taper (%g rev/s, pitch %g): %.4f mm/s at the corner",
                cs[k][0], pitch, vcorner);
    }
}

/* a thread too fast for the axis is reported; with a coarse encoder at a
 * low speed the speed measured dips under the bound now and then, which
 * reset the time over it, and nothing was reported. Nor is a thread just
 * within the bound reported. */
static void testOverrun(void)
{
    static const double cs[][3] = {
        /* rev/s, share of the axis speed, encoder counts */
        {1.9, 1.11, 400},
        {12.0, 1.11, 4096},
        {1.9, 0.95, 400},
        {12.0, 0.95, 4096},
    };
    unsigned k;
    int tap;
    for (tap = 0; tap < 2; tap++)
    for (k = 0; k < sizeof(cs) / sizeof(cs[0]); k++) {
        EmcPose top, bot, back;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        long c;
        int done = 0, reported = 0;
        double pitch = 200 * cs[k][1] / cs[k][0];
        memset(&top, 0, sizeof(top));
        top.tran.z = -5;
        bot = back = top;
        bot.tran.z = -150;
        back.tran.x = 10;
        memset(&sp, 0, sizeof(sp));
        sp.cmd = sp.speed = cs[k][0];
        sp.rate = 1e9;
        sp.at_rev = 1;
        sp.counts = cs[k][2];
        sp.pos = 0.3;
        setup(200, 2000, 50000, &top);
        memset(&m, 0, sizeof(m));
        scGeomLine(&m.geom, &top, &bot);
        m.id = 1;
        m.canon_type = 2;
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.tolerance = 0.01;
        m.ini_maxvel = 200;
        m.sync = TC_SYNC_POSITION;
        m.uu_per_rev = pitch;
        m.atspeed = 1;
        if (tap) {
            m.kind = SC_MOVE_TAP;
            m.tap_scale = 1;
            back.tran.z = top.tran.z;
        }
        CHECK(scAddMove(&m) == 0, "add thread");
        m.kind = SC_MOVE_PATH;
        scGeomLine(&m.geom, tap ? &top : &bot, &back);
        m.id = 2;
        m.vel = 100;
        m.sync = TC_SYNC_NONE;
        m.uu_per_rev = 0;
        m.atspeed = 0;
        CHECK(scAddMove(&m) == 0, "add retract");
        spindleIn(&in);
        limInit(&l, 200, 2000, 50000);
        for (c = 0; c < 100000 && !done; c++) {
            spStep();
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            reported |= out.sync_overrun != 0;
            done = out.done && c > 10;
        }
        CHECK(done && limOk(&l) && reported == (cs[k][1] > 1.0),
                "%s at %g of the axis speed (%g rev/s, %g counts): overrun %sreported%s",
                tap ? "tap" : "thread", cs[k][1], cs[k][0], cs[k][2], reported ? "" : "not ", done ? "" : ", did not finish");
    }
}

/* canon lowers a move's acceleration to what the joints of a kinematics
 * that is not the identity can follow: a square of lines X/Y 40, the
 * second and third side capped, blended into each other. Their axis
 * acceleration has to stay within the cap, with the jerk lowered as much;
 * it ran at the axis limits, and a 5axiskins swing tripped a following
 * error (tests/kins-limits/swing). */
static void testAccCap(void)
{
    EmcPose p[5];
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l, lc;
    long c;
    int k, done = 0;
    static const double cap[4] = {0.0, 400.0, 400.0, 0.0};
    memset(p, 0, sizeof(p));
    p[1].tran.x = 40;
    p[2].tran.x = 40;
    p[2].tran.y = 40;
    p[3].tran.y = 40;
    setup(200, 2000, 50000, &p[0]);
    memset(&m, 0, sizeof(m));
    m.canon_type = 2;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.tolerance = 0.05;
    m.vel = 150;
    m.ini_maxvel = 200;
    for (k = 0; k < 4; k++) {
        scGeomLine(&m.geom, &p[k], &p[(k + 1) % 4]);
        m.id = k + 1;
        m.acc = cap[k];
        CHECK(scAddMove(&m) == 0, "add side %d", k + 1);
    }
    cycleIn(&in);
    limInit(&l, 200, 2000, 50000);
    limInit(&lc, 200, 400, 50000 * 400.0 / 2000.0);
    for (c = 0; c < 100000 && !done; c++) {
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        /* well inside the capped sides, away from the blends into them */
        if ((out.id == 2 && out.pos.tran.y > 5 && out.pos.tran.y < 35)
                || (out.id == 3 && out.pos.tran.x > 5 && out.pos.tran.x < 35)) {
            limStep(&lc, &out.pos);
        } else {
            lc.n = 0;   /* a new history, the maxima kept */
        }
        done = out.done && c > 10;
    }
    CHECK(done && limOk(&l) && lc.ra <= 1.0 + 1e-4 && lc.rj <= 1.0 + 1e-3,
            "acceleration capped by canon: a %.4f j %.4f of the cap, overall a %.4f j %.4f%s",
            lc.ra, lc.rj, l.ra, l.rj, done ? "" : ", did not finish");
}

/* a G33.1 Z-5..-25 behind a spindle of rps counted counts a revolution,
 * that goes to rps2 at rate from Z-8 on the way in */
static void tapBound(double V, double rps, double rps2, double rate, double pitch, double counts,
        const char *what)
{
    EmcPose top, bot;
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    int done = 0, sped = 0;
    memset(&top, 0, sizeof(top));
    top.tran.z = -5;
    bot = top;
    bot.tran.z = -25;
    memset(&sp, 0, sizeof(sp));
    sp.cmd = sp.speed = rps;
    sp.rate = rate;
    sp.at_rev = 1;
    sp.counts = counts;
    setup(V, 2000, 50000, &top);
    memset(&m, 0, sizeof(m));
    scGeomLine(&m.geom, &top, &bot);
    m.id = 1;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.ini_maxvel = V;
    m.sync = TC_SYNC_POSITION;
    m.uu_per_rev = pitch;
    m.atspeed = 1;
    m.kind = SC_MOVE_TAP;
    m.tap_scale = 1;
    CHECK(scAddMove(&m) == 0, "add tap");
    spindleIn(&in);
    limInit(&l, V, 2000, 50000);
    memset(&out, 0, sizeof(out));
    for (c = 0; c < 400000 && !done; c++) {
        if (!sped && out.pos.tran.z < -8) {
            sp.cmd = sp.cmd > 0 ? rps2 : -rps2;
            sped = 1;
        }
        spStep();
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        done = out.done && c > 10;
    }
    CHECK(done && limOk(&l), "tap behind %s: v %.4f a %.4f j %.4f%s", what, l.rv, l.ra, l.rj,
            done ? "" : ", did not finish");
}

/* 12: a rigid tap follows the spindle's acceleration, seen from the
 * spindle; the speed bound was set at the speed the spindle had when the
 * tracking was planned, and past its end the motion went on with the
 * spindle's acceleration (sync fuzz seed 30703, 1.24 times the speed;
 * at 60 mm/s 10 % of the seeds). Now the motion falls behind a spindle
 * that would take it past the bound and ramps its acceleration out */
static void testTapSpeedBound(void)
{
    tapBound(200, 24, 58, 80, 2.74, 0, "a spindle speeding up to 159 mm/s");
    tapBound(60, 24.8, 24.8, 105, 2.99, 4096, "a spindle reversing at 74 mm/s, over 60");
    tapBound(60, 17.5, 25, 96, 1.85, 4096, "a counted spindle speeding up to near 60 mm/s");
}

/* 13: two G33.1 (or G33) Z-5..-25 one after the other, with a dwell
 * between where the queue runs empty while the spindle turns on, or
 * none. The second went on in step with the first: on the lathe its
 * catch-up took Z 15 mm up, the wrong way, at full speed. It must stay
 * within the move and its overrun, and start at the index again */
static void testSyncAfterDwell(void)
{
    int tap, dwell;
    for (tap = 0; tap < 2; tap++) {
        for (dwell = 0; dwell < 2; dwell++) {
            EmcPose top, bot;
            sc_move_in m;
            sc_cycle_in in;
            sc_cycle_out out;
            lim l;
            long c;
            int k, requests = 0, was_req = 0;
            double zmin = 0, zmax = -1e9;
            memset(&top, 0, sizeof(top));
            top.tran.z = -5;
            bot = top;
            bot.tran.z = -25;
            memset(&sp, 0, sizeof(sp));
            sp.cmd = sp.speed = 10;
            sp.rate = 1e9;
            sp.at_rev = 1;
            setup(100, 1000, 50000, &top);
            spindleIn(&in);
            limInit(&l, 100, 1000, 50000);
            memset(&out, 0, sizeof(out));
            for (k = 0; k < 2; k++) {
                memset(&m, 0, sizeof(m));
                scGeomLine(&m.geom, &top, &bot);
                m.id = 1 + k;
                m.indexer_jnum = -1;
                m.term_cond = TC_TERM_COND_PARABOLIC;
                m.ini_maxvel = 100;
                m.sync = TC_SYNC_POSITION;
                m.uu_per_rev = 1.0;
                m.atspeed = 1;
                if (tap) {
                    m.kind = SC_MOVE_TAP;
                    m.tap_scale = 1;
                }
                CHECK(scAddMove(&m) == 0, "add move %d", k);
                if (!tap && k == 0) {
                    /* a thread ends where the next starts: back up first */
                    sc_move_in b;
                    memset(&b, 0, sizeof(b));
                    scGeomLine(&b.geom, &bot, &top);
                    b.id = 10;
                    b.indexer_jnum = -1;
                    b.term_cond = TC_TERM_COND_STOP;
                    b.vel = b.ini_maxvel = 100;
                    CHECK(scAddMove(&b) == 0, "add return");
                }
                for (c = 0; c < 100000; c++) {
                    spStep();
                    scCycle(&in, &out);
                    limStep(&l, &out.pos);
                    if (sp.index_req && !was_req) {
                        requests++;
                    }
                    was_req = sp.index_req;
                    zmin = fmin(zmin, out.pos.tran.z);
                    zmax = fmax(zmax, out.pos.tran.z);
                    if (out.done && c > 10) {
                        break;
                    }
                }
                for (c = 0; dwell && c < 777; c++) {
                    spStep();
                    scCycle(&in, &out);
                    limStep(&l, &out.pos);
                }
            }
            /* a tap runs past the start while the spindle reverses */
            CHECK(limOk(&l) && zmax < -5 + (tap ? 0.5 : 1e-6) && zmin > -25.5 && requests == 2,
                    "%s after %s: Z %.3f..%.3f, %d index requests, v %.4f a %.4f j %.4f",
                    tap ? "tap" : "thread", dwell ? "a dwell" : "another", zmin, zmax, requests,
                    l.rv, l.ra, l.rj);
        }
    }
}

/* two passes of a thread with G95 feed moves back between them, the
 * second pass has to wait for the index again: a feed per revolution is
 * synchronized to the spindle by velocity only, which kept the thread's
 * sync, and the second pass followed a target counted from the first,
 * running at the speed cap to catch up with it */
static void testSyncAfterFeedPerRev(void)
{
    int tap;
    for (tap = 0; tap < 2; tap++) {
        EmcPose top, bot, out1, out2;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        long c;
        int k, requests = 0, was_req = 0, done = 0;
        double vmax1 = 0.0, vmax2 = 0.0;
        memset(&top, 0, sizeof(top));
        top.tran.z = -5;
        bot = top;
        bot.tran.z = -25;
        out1 = bot;
        out1.tran.x = 2;
        out2 = top;
        out2.tran.x = 2;
        memset(&sp, 0, sizeof(sp));
        sp.cmd = sp.speed = 10;
        sp.rate = 1e9;
        sp.at_rev = 1;
        sp.pos = 0.3;
        setup(200, 2000, 50000, &top);
        memset(&m, 0, sizeof(m));
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_STOP;
        m.ini_maxvel = 200;
        for (k = 0; k < 2; k++) {
            m.kind = tap ? SC_MOVE_TAP : SC_MOVE_PATH;
            m.tap_scale = 1;
            scGeomLine(&m.geom, &top, &bot);
            m.id = 1 + 10 * k;
            m.sync = TC_SYNC_POSITION;
            m.uu_per_rev = 1.5;
            m.atspeed = 1;
            m.vel = 0;
            CHECK(scAddMove(&m) == 0, "add pass %d", k);
            if (k == 0) {
                /* G1 out, back and in again at 0.2 mm/rev */
                EmcPose const *pts[4] = {tap ? &top : &bot, tap ? &out2 : &out1, &out2, &top};
                int i;
                m.kind = SC_MOVE_PATH;
                m.sync = TC_SYNC_VELOCITY;
                m.uu_per_rev = 0.2;
                m.atspeed = 0;
                for (i = 0; i < 3; i++) {
                    if (scGeomLine(&m.geom, pts[i], pts[i + 1]) != 0) {
                        continue;
                    }
                    m.id = 2 + i;
                    CHECK(scAddMove(&m) == 0, "add feed move %d", i);
                }
            }
        }
        spindleIn(&in);
        limInit(&l, 200, 2000, 50000);
        for (c = 0; c < 200000 && !done; c++) {
            spStep();
            in.spindle_speed = sp.speed;
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            if (sp.index_req && !was_req) {
                requests++;
            }
            was_req = sp.index_req;
            if (out.id == 1 && fabs(out.v) > vmax1) {
                vmax1 = fabs(out.v);
            }
            if (out.id == 11 && fabs(out.v) > vmax2) {
                vmax2 = fabs(out.v);
            }
            done = out.done && c > 10;
        }
        /* the second pass after the index, a thread no faster than the
         * first, which catches up with the spindle from rest the same way
         * (a tap goes back to its start faster) */
        CHECK(done && limOk(&l) && requests == 2 && (tap || vmax2 < vmax1 * 1.2),
                "%s pass after G95 moves: %d index requests, passes up to %.2f and %.2f mm/s, "
                "v %.4f a %.4f j %.4f%s", tap ? "tap" : "thread", requests, vmax1, vmax2,
                l.rv, l.ra, l.rj, done ? "" : ", did not finish");
    }
}

/* single block: motion pauses once the move id changes while stepping;
 * the planner stops at the end of each move first, as stock tp does, not
 * braking only inside the next one */
static void testSingleBlock(void)
{
    static const double pts[][2] = {{0, 0}, {30, 0}, {30, 20}, {60, 20}, {90, 20}, {90, 0}};
    EmcPose a, b;
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    int k, steps = 0, id_step = -1, done = 0;
    double over, worst = 0.0;
    memset(&a, 0, sizeof(a));
    setup(200, 2000, 50000, &a);
    for (k = 0; k + 1 < 6; k++) {
        a.tran.x = pts[k][0];
        a.tran.y = pts[k][1];
        b = a;
        b.tran.x = pts[k + 1][0];
        b.tran.y = pts[k + 1][1];
        memset(&m, 0, sizeof(m));
        scGeomLine(&m.geom, &a, &b);
        m.id = 1 + k;
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.tolerance = 0.05;
        m.vel = 100;
        m.ini_maxvel = 200;
        CHECK(scAddMove(&m) == 0, "add move %d", k);
    }
    cycleIn(&in);
    limInit(&l, 200, 2000, 50000);
    in.pausing = 1;
    over = -1.0;
    for (c = 0; c < 100000 && !done; c++) {
        EmcPose p0 = out.pos;
        if (in.pausing && (c < 5 || out.v == 0.0)) {
            if (over >= 0.0) {
                worst = fmax(worst, over);
            }
            /* step: on until the id changes */
            in.pausing = 0;
            in.stepping = 1;
            id_step = c < 5 ? -1 : out.id;
            over = -1.0;
            steps++;
        }
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        if (c > 0 && over >= 0.0) {
            over += hypot(out.pos.tran.x - p0.tran.x, out.pos.tran.y - p0.tran.y);
        }
        if (id_step < 0 && out.id > 0) {
            id_step = out.id;
        }
        if (in.stepping && id_step > 0 && out.id != id_step) {
            in.stepping = 0;
            in.pausing = 1;
            over = 0.0;
        }
        done = out.done && c > 10 && !in.stepping;
    }
    CHECK(done && limOk(&l) && worst < 0.01 && steps >= 5,
            "single block: %d steps, %.4f mm on past the end of a move, v %.4f a %.4f j %.4f%s",
            steps, worst, l.rv, l.ra, l.rj, done ? "" : ", did not finish");
}

/* a rapid into a feed move, and a feed move into a rapid, under G64:
 * the corner is reached at rest, not blended, as with stock tp */
static void testRapidFeedCorner(void)
{
    int order;
    for (order = 0; order < 2; order++) {
        EmcPose a, b, c2;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        long c;
        double dmin = 1e9;
        memset(&a, 0, sizeof(a));
        b = a;
        b.tran.x = 30;
        c2 = b;
        c2.tran.y = 20;
        setup(200, 2000, 50000, &a);
        memset(&m, 0, sizeof(m));
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.tolerance = 0.5;
        m.ini_maxvel = 200;
        scGeomLine(&m.geom, &a, &b);
        m.id = 1;
        m.canon_type = order ? 2 : 1;
        m.vel = order ? 100 : 200;
        CHECK(scAddMove(&m) == 0, "add first");
        scGeomLine(&m.geom, &b, &c2);
        m.id = 2;
        m.canon_type = order ? 1 : 2;
        m.vel = order ? 200 : 100;
        CHECK(scAddMove(&m) == 0, "add second");
        cycleIn(&in);
        for (c = 0; c < 100000; c++) {
            scCycle(&in, &out);
            dmin = fmin(dmin, hypot(out.pos.tran.x - 30, out.pos.tran.y));
            if (out.done && c > 10) {
                break;
            }
        }
        CHECK(dmin < 1e-9, "%s: passes the corner %.4f mm off",
                order ? "feed into a rapid" : "rapid into a feed", dmin);
    }
}

/* the max velocity slider at 0 holds the motion, as with stock tp; it
 * ran at full speed, though 0.001 crawled */
static void testSliderZero(void)
{
    EmcPose a, b;
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    int done = 0;
    double x_early = 0.0, x_held = 0.0, x_held2 = 0.0;
    memset(&a, 0, sizeof(a));
    b = a;
    b.tran.x = 100;
    setup(200, 2000, 50000, &a);
    memset(&m, 0, sizeof(m));
    scGeomLine(&m.geom, &a, &b);
    m.id = 1;
    m.canon_type = 2;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_STOP;
    m.vel = 100;
    m.ini_maxvel = 200;
    m.vlimit_scale = 1.0;
    CHECK(scAddMove(&m) == 0, "add move");
    cycleIn(&in);
    limInit(&l, 200, 2000, 50000);
    for (c = 0; c < 100000 && !done; c++) {
        in.vlimit = c < 300 ? 0.0 : c < 800 ? 50.0 : c < 2000 ? 0.0 : 200.0;
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        if (c == 299) {
            x_early = out.pos.tran.x;
        }
        if (c == 1500) {
            x_held = out.pos.tran.x;
        }
        if (c == 1999) {
            x_held2 = out.pos.tran.x;
        }
        done = out.done && c > 2000;
    }
    CHECK(done && limOk(&l) && x_early == 0.0 && x_held > 0.0 && x_held2 == x_held
            && fabs(out.pos.tran.x - 100) < 1e-9,
            "slider at 0: X %.4f before, %.4f and %.4f held, v %.4f a %.4f j %.4f%s",
            x_early, x_held, x_held2, l.rv, l.ra, l.rj, done ? "" : ", did not finish");
}

/* a corner blend keeps to canon's acceleration cap for the joints too,
 * not to the axis limits only: with the cap at a quarter of the axes, each
 * axis stays under a quarter through the corner */
static void testBlendJointCap(void)
{
    int capped;
    double peak[2] = {0.0, 0.0};
    for (capped = 0; capped < 2; capped++) {
        EmcPose a, b, c2;
        sc_move_in m;
        sc_cycle_in in;
        sc_cycle_out out;
        double h[3][2] = {{0}};
        long c;
        int n = 0, k;
        memset(&a, 0, sizeof(a));
        b = a;
        b.tran.x = 30;
        c2 = b;
        c2.tran.y = 30;
        setup(200, 2000, 50000, &a);
        memset(&m, 0, sizeof(m));
        m.indexer_jnum = -1;
        m.term_cond = TC_TERM_COND_PARABOLIC;
        m.tolerance = 0.5;
        m.ini_maxvel = 200;
        m.canon_type = 2;
        m.vel = 200;
        m.acc = capped ? 500 : 2000;
        scGeomLine(&m.geom, &a, &b);
        m.id = 1;
        CHECK(scAddMove(&m) == 0, "add first");
        scGeomLine(&m.geom, &b, &c2);
        m.id = 2;
        CHECK(scAddMove(&m) == 0, "add second");
        cycleIn(&in);
        for (c = 0; c < 100000; c++) {
            scCycle(&in, &out);
            h[2][0] = h[1][0]; h[2][1] = h[1][1];
            h[1][0] = h[0][0]; h[1][1] = h[0][1];
            h[0][0] = out.pos.tran.x;
            h[0][1] = out.pos.tran.y;
            if (++n >= 3) {
                for (k = 0; k < 2; k++) {
                    double acc = fabs(h[0][k] - 2 * h[1][k] + h[2][k]) / (DT * DT);
                    peak[capped] = fmax(peak[capped], acc);
                }
            }
            if (out.done && c > 10) {
                break;
            }
        }
        CHECK(out.done, "%s: did not finish", capped ? "capped" : "uncapped");
    }
    CHECK(peak[1] <= 500 * (1 + 1e-3), "capped: an axis reaches %.1f mm/s2, over the cap 500", peak[1]);
    CHECK(peak[0] > 600, "uncapped: an axis reaches only %.1f mm/s2, the axes allow 2000", peak[0]);
}

/* 22: a circle written as chords of 0.5-1 mm runs at the feed through
 * them, within the tolerance of the chords and the limits, also with the
 * moves coming in slower than the motion takes them */
/* 23: the joints of a kinematics that is not the identity keep to their
 * own limits, tighter than the axes', on lines, corner blends and a chain
 * of chords: a skewed one (linear) and a polar one about (0, -60) */
static int kinsType;
static double kinsUnit = 1.0;   /* lengths in units of this many mm */
static int verbose;
static int kinsInv(sc_vec const *p, double *q)
{
    double x = p->v[0], y = p->v[1], R = 60.0 / kinsUnit;
    if (kinsType == 0) {
        q[0] = x + 0.5 * y;
        q[1] = y;
    } else {
        q[0] = hypot(x, y + R);
        q[1] = R * atan2(x, y + R);
    }
    q[2] = p->v[2];
    return 0;
}

static void kinsPath(EmcPose *p, int *id, double F)
{
    int k;
    line(p, 30, 0, 0, ++*id, F, 0.05);
    line(p, 30, 25, 0, ++*id, F, 0.05);
    line(p, -20, 5, 0, ++*id, F, 0.05);
    line(p, -20, 25, 0, ++*id, F, 0.05);
    for (k = 1; k <= 60; k++) {
        double th = M_PI * k / 30.0;
        line(p, -20 + 10.0 * cos(th), 15 + 10.0 * sin(th) + 10.0, 0, ++*id, F, 0.02);
    }
    line(p, 0, 0, 0, ++*id, F, 0.05);
}

static void testKinsJoints(void)
{
    int type, with;
    for (type = 0; type < 2; type++) {
        double over[2] = {0, 0};
        long t[2] = {0, 0};
        for (with = 0; with < 2; with++) {
            const double F = 180.0;
            EmcPose p, q;
            sc_cycle_in in;
            sc_cycle_out out;
            sc_kins k;
            lim l;
            int id = 0, i;
            long c;
            sc_vec v;
            memset(&p, 0, sizeof(p));
            setup(200, 1500, 50000, &p);
            kinsType = type;
            memset(&k, 0, sizeof(k));
            k.n = 3;
            k.inverse = kinsInv;
            for (i = 0; i < 3; i++) {
                k.vel[i] = 120;
                k.acc[i] = 900;
                k.jerk[i] = 25000;
            }
            scSetKins(with ? &k : 0);
            kinsPath(&p, &id, F);
            limInit(&l, 120, 900, 25000);
            cycleIn(&in);
            for (c = 0; c < 400000; c++) {
                scCycle(&in, &out);
                scVecFromPose(&v, &out.pos);
                kinsInv(&v, &q.tran.x);
                limStep(&l, &q);
                if (out.done && c > 10) {
                    break;
                }
            }
            CHECK(out.done, "kins %d %d: did not finish", type, with);
            over[with] = fmax(l.rv, fmax(l.ra, l.rj));
            t[with] = c;
            if (with) {
                CHECK(limOk(&l), "kins %d: joints v %.4f a %.4f j %.4f of their limits", type,
                        l.rv, l.ra, l.rj);
                CHECK(scKinsFailures() == 0, "kins %d: %u failures", type, scKinsFailures());
                if (verbose) {
                    printf("kins %d: joints v %.3f a %.3f j %.3f of their limits\n", type, l.rv, l.ra, l.rj);
                }
            }
        }
        scSetKins(0);
        /* the test means something: without them the joints go over */
        CHECK(over[0] > 1.05, "kins %d: joints only %.3f of their limits unbounded", type, over[0]);
        if (verbose) {
            printf("kins %d: %.3f s bounded, %.3f s not (joints at %.2f of their limits)\n", type,
                    t[1] * DT, t[0] * DT, over[0]);
        }
    }
}

/* 24: a long line past the pole of a polar kinematics, where one joint
 * turns six times faster in the middle than the line runs, and hardly at
 * all at its ends: it runs fast where the joints let it, not at the pace
 * of its middle all along, and the joints keep to their limits */
static long kinsSplit(double unit, double *vmaxp, double *vmidp)
{
    const double F = 180.0 / unit;
    EmcPose p, q;
    sc_cycle_in in;
    sc_cycle_out out;
    sc_kins k;
    lim l;
    sc_vec v;
    double vmid = 0.0, vmax = 0.0;
    long c;
    int i;
    memset(&p, 0, sizeof(p));
    p.tran.x = -55 / unit;
    p.tran.y = -50 / unit;
    setup(200 / unit, 1500 / unit, 50000 / unit, &p);
    kinsType = 1;
    kinsUnit = unit;
    memset(&k, 0, sizeof(k));
    k.n = 3;
    k.inverse = kinsInv;
    for (i = 0; i < 3; i++) {
        k.vel[i] = 120 / unit;
        k.acc[i] = 900 / unit;
        k.jerk[i] = 25000 / unit;
    }
    scSetKins(&k);
    line(&p, 55 / unit, -50 / unit, 0, 1, F, 0.05 / unit);
    limInit(&l, 120 / unit, 900 / unit, 25000 / unit);
    cycleIn(&in);
    memset(&out, 0, sizeof(out));
    for (c = 0; c < 400000; c++) {
        scCycle(&in, &out);
        scVecFromPose(&v, &out.pos);
        kinsInv(&v, &q.tran.x);
        limStep(&l, &q);
        if (fabs(out.pos.tran.x) < 0.5 / unit) {
            vmid = fmax(vmid, out.v);
        }
        vmax = fmax(vmax, out.v);
        if (out.done && c > 10) {
            break;
        }
    }
    scSetKins(0);
    kinsUnit = 1.0;
    CHECK(out.done, "split %g: did not finish", unit);
    CHECK(limOk(&l), "split %g: joints v %.4f a %.4f j %.4f of their limits", unit, l.rv, l.ra,
            l.rj);
    *vmaxp = vmax * unit;
    *vmidp = vmid * unit;
    return c;
}

/* and the same in inches, where the lengths the planner works to on the
 * kinematics are 25.4 times longer (see Unit-dependent constants in the
 * README): it keeps to the limits there too */
static void testKinsSplit(void)
{
    double vmax, vmid, vmax_in, vmid_in;
    long c = kinsSplit(1.0, &vmax, &vmid);
    long c_in = kinsSplit(25.4, &vmax_in, &vmid_in);
    CHECK(vmax > 3.0 * vmid, "split: %.2f at the ends, %.2f in the middle", vmax, vmid);
    CHECK(vmax_in > 3.0 * vmid_in, "split in inches: %.2f at the ends, %.2f in the middle",
            vmax_in, vmid_in);
    if (verbose) {
        printf("split: %.3f s (%.3f s in inches), %.1f mm/s at the ends, %.1f in the middle\n",
                c * DT, c_in * DT, vmax, vmid);
    }
}

/* 25: lines that zigzag within the tolerance, 0.25 mm long with 10 degree
 * corners, as in a planner load test: a chain through the corners follows
 * every turn and its jerk keeps it at some 80 % of the feed; blends cut
 * across and it runs at the feed */
static void testZigzagChain(void)
{
    const double F = 567.0 / 60.0;
    EmcPose p;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    double vmin = 1e9;
    long c;
    int k;
    memset(&p, 0, sizeof(p));
    setup(200, 2000, 50000, &p);
    for (k = 1; k <= 400; k++) {
        line(&p, 0.24905 * k, k & 1 ? 0.0218 : 0.0, 0, k, F, 0.05);
    }
    limInit(&l, 200, 2000, 50000);
    cycleIn(&in);
    memset(&out, 0, sizeof(out));
    for (c = 0; c < 100000; c++) {
        scCycle(&in, &out);
        limStep(&l, &out.pos);
        if (out.pos.tran.x > 20 && out.pos.tran.x < 80) {
            vmin = fmin(vmin, out.v);
        }
        if (out.done && c > 10) {
            break;
        }
    }
    CHECK(out.done, "zigzag: did not finish");
    CHECK(limOk(&l), "zigzag: v %.4f a %.4f j %.4f", l.rv, l.ra, l.rj);
    CHECK(vmin > 0.98 * F, "zigzag: %.3f mm/s at the slowest, the feed is %.3f", vmin, F);
    if (verbose) {
        printf("zigzag: %.3f s, %.3f mm/s at the slowest of %.3f\n", c * DT, vmin, F);
    }
}

static void testChordChain(void)
{
    int slow;
    for (slow = 0; slow < 2; slow++) {
        const double R = 4.0, F = 50.0, tol = 0.05;
        EmcPose p;
        sc_cycle_in in;
        sc_cycle_out out;
        lim l;
        unsigned seed = 12345;
        double th = 0.0, vmid = 1e9, rmin = 1e9, rmax = 0.0;
        int id = 0, n = 0, done_adding = 0;
        long c;
        memset(&p, 0, sizeof(p));
        p.tran.x = R;
        setup(200, 1500, 50000, &p);
        limInit(&l, 200, 1500, 50000);
        cycleIn(&in);
        for (c = 0; c < 200000; c++) {
            int burst = slow ? (c % 25 == 0) : 1000;
            while (burst-- > 0 && !done_adding) {
                double ch;
                seed = seed * 1103515245u + 12345u;
                ch = 0.5 + 0.5 * ((seed >> 8) & 0xffff) / 65535.0;
                th += 2.0 * asin(0.5 * ch / R);
                if (th > 6.0 * M_PI) {
                    th = 6.0 * M_PI;
                    done_adding = 1;
                }
                line(&p, R * cos(th), R * sin(th), 0, ++id, F, tol);
            }
            scCycle(&in, &out);
            limStep(&l, &out.pos);
            if (out.id > 0) {
                double r = hypot(out.pos.tran.x, out.pos.tran.y);
                double a = atan2(out.pos.tran.y, out.pos.tran.x);
                rmin = fmin(rmin, r);
                rmax = fmax(rmax, r);
                n++;
                /* the middle turn, at speed */
                if (!slow && out.id > id / 3 && out.id < 2 * id / 3 && a == a) {
                    vmid = fmin(vmid, out.v);
                }
            }
            if (done_adding && out.done && c > 10) {
                break;
            }
        }
        CHECK(out.done, "chain %d: did not finish", slow);
        CHECK(limOk(&l), "chain %d: v %.4f a %.4f j %.4f of the limits", slow, l.rv, l.ra, l.rj);
        CHECK(rmin > R - tol && rmax < R + 1e-9, "chain %d: radius %.4f..%.4f, chords within %.3f", slow,
                rmin, rmax, tol);
        CHECK(fabs(out.pos.tran.x - R) < 1e-9 && fabs(out.pos.tran.y) < 1e-6,
                "chain %d: ends at %.9f %.9f", slow, out.pos.tran.x, out.pos.tran.y);
        if (!slow) {
            CHECK(vmid > 0.98 * F, "chain: %.2f mm/s on the middle turn, feed %.0f", vmid, F);
        }
    }
}
int main(int argc, char **argv)
{
    verbose = argc > 1 && strcmp(argv[1], "-v") == 0;
    testStopInDecel();
    testShortReverse();
    testReverseOverride();
    testBlendAtRest();
    testIndexFirstCycle();
    testIndexLateClear();
    testPauseIndexWait();
    testFastSpindleTap();
    testHelixBlendTime();
    testReversal();
    testThreadRipple();
    testThreadIntoTaper();
    testThreadCatchUp();
    testOverrun();
    testAccCap();
    testSyncAfterFeedPerRev();
    testSingleBlock();
    testRapidFeedCorner();
    testSliderZero();
    testBlendJointCap();
    testChordChain();
    testKinsJoints();
    testKinsSplit();
    testZigzagChain();
    testTapSpeedBound();
    testSyncAfterDwell();
    if (verbose || failures) {
        printf("%s: %d failures\n", failures ? "FAIL" : "ok", failures);
    } else {
        printf("ok: 0 failures (regressions)\n");
    }
    return failures != 0;
}
