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

/* ------------------------------------------------------------ spindle */

/* a spindle: the speed goes to the command at a limited rate, the count
 * resets at the index when one is asked for */
static struct {
    double cmd, speed, pos;     /* rev/s, rev */
    double rate;                /* rev/s^2 */
    int index_req;
    double counts;              /* encoder counts per revolution, 0 for exact */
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
}

static void spScale(int s, double f)
{
    (void)s;
    sp.cmd *= f;
}

static void spStep(double dt)
{
    double dv = sp.cmd - sp.speed, m = sp.rate * dt;
    sp.speed += dv > m ? m : dv < -m ? -m : dv;
    double old = sp.pos;
    sp.pos += sp.speed * dt;
    if (sp.index_req && floor(sp.pos) != floor(old)) {
        sp.pos -= floor(sp.pos);
        sp.index_req = 0;
    }
}

static void lineMove(sc_move_in *m, EmcPose const *a, EmcPose const *b, int id, double F)
{
    memset(m, 0, sizeof(*m));
    CHECK(scGeomLine(&m->geom, a, b) == 0, "line %d", id);
    m->id = id;
    m->canon_type = 2;
    m->indexer_jnum = -1;
    m->term_cond = TC_TERM_COND_PARABOLIC;
    m->tolerance = 0.01;
    m->vel = F;
    m->ini_maxvel = VMAX;
}

static EmcPose xyz(double x, double y, double z)
{
    EmcPose p;
    memset(&p, 0, sizeof(p));
    p.tran.x = x;
    p.tran.y = y;
    p.tran.z = z;
    return p;
}

/* axis motion by differences, as share of the limits */
typedef struct {
    double h[4][3];
    int n;
    double rv, ra, rj;
} lim;

static void limStep(lim *l, EmcPose const *p, double V, double A, double J)
{
    int i, k;
    for (k = 3; k > 0; k--) {
        memcpy(l->h[k], l->h[k - 1], sizeof(l->h[0]));
    }
    l->h[0][0] = p->tran.x;
    l->h[0][1] = p->tran.y;
    l->h[0][2] = p->tran.z;
    if (++l->n < 4) {
        return;
    }
    for (i = 0; i < 3; i++) {
        double (*h)[3] = l->h;
        double v = (h[0][i] - h[1][i]) / DT;
        double a = (h[0][i] - 2 * h[1][i] + h[2][i]) / (DT * DT);
        double j = (h[0][i] - 3 * h[1][i] + 3 * h[2][i] - h[3][i]) / (DT * DT * DT);
        l->rv = fmax(l->rv, fabs(v) / V);
        l->ra = fmax(l->ra, fabs(a) / A);
        l->rj = fmax(l->rj, fabs(j) / J);
    }
}

static void spindleIn(sc_cycle_in *in)
{
    memset(in, 0, sizeof(*in));
    in->dt = DT;
    in->feed_scale = 1.0;
    in->spindles_at_speed = 1;
    in->toggle_dio = toggle;
    in->spindle_revs = spRevs;
    in->index_pending = spIndexPending;
    in->request_index = spRequestIndex;
    in->scale_spindle = spScale;
}

static void axesInit(void)
{
    sc_axlim ax;
    int i;
    memset(&ax, 0, sizeof(ax));
    for (i = 0; i < 3; i++) {
        ax.vel[i] = VMAX;
        ax.acc[i] = AMAX;
        ax.jerk[i] = JMAX;
    }
    scSetAxisLimits(&ax);
    scSetMaxFeedScale(2.0);
}

/* G33 along Z between two feeds: the thread follows the spindle, the
 * motion stays within the limits, a pause waits for the end of the thread */
static void testThread(double rps, double pitch, double offset, int pause, int verbose)
{
    EmcPose p0 = xyz(0, 0, 0), p1 = xyz(10, 0, 5), p2 = xyz(10, 0, -40), p3 = xyz(20, 0, -40);
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    double span_lo = 1e9, span_hi = -1e9, zmin = 1e9;
    int synced_seen = 0, moved = 0, last_id = 0, last_sync = 0;
    double last_z = 0;
    memset(&l, 0, sizeof(l));
    memset(&sp, 0, sizeof(sp));
    sp.cmd = sp.speed = rps;
    sp.rate = 100;
    sp.pos = 0.3;
    scReset(&p0);
    axesInit();
    lineMove(&m, &p0, &p1, 1, 100);
    CHECK(scAddMove(&m) == 0, "thread add 1");
    lineMove(&m, &p1, &p2, 2, 0);
    m.sync = TC_SYNC_POSITION;
    m.uu_per_rev = pitch;
    m.angle_offset = offset;
    CHECK(scAddMove(&m) == 0, "thread add 2");
    lineMove(&m, &p2, &p3, 3, 100);
    CHECK(scAddMove(&m) == 0, "thread add 3");
    spindleIn(&in);
    for (c = 0; c < 200000; c++) {
        in.pausing = pause && c > 1500 && c < 3000;
        spStep(DT);
        /* the position commanded last cycle is for the spindle now */
        if (last_id == 2 && last_sync && last_z < -5.0 && last_z > -35.0) {
            /* the thread: z = 5 - pitch * (revs - offset) */
            double ph = last_z - 5.0 + pitch * (sp.pos - offset);
            span_lo = fmin(span_lo, ph);
            span_hi = fmax(span_hi, ph);
            zmin = fmin(zmin, last_z);
            moved = 1;
        }
        scCycle(&in, &out);
        limStep(&l, &out.pos, VMAX, AMAX, JMAX);
        synced_seen |= out.spindle_sync;
        last_id = out.id;
        last_sync = out.spindle_sync;
        last_z = out.pos.tran.z;
        if (out.done && c > 10) {
            break;
        }
    }
    if (verbose) {
        printf("thread %.1f rps pitch %.2f offset %.2f%s: v %.4f a %.4f j %.4f phase %.2e..%.2e\n",
                rps, pitch, offset, pause ? " pause" : "", l.rv, l.ra, l.rj, span_lo, span_hi);
    }
    CHECK(c < 200000, "thread did not finish");
    CHECK(synced_seen && moved, "thread never synchronized");
    CHECK(l.rv <= 1.0 + 1e-6 && l.ra <= 1.0 + 1e-4 && l.rj <= 1.0 + 1e-3,
            "thread limits v %.4f a %.4f j %.4f", l.rv, l.ra, l.rj);
    /* past the lead in and before the slow down at the end: on the
     * spindle within the tracking tolerance */
    CHECK(span_hi - span_lo < 0.005 * pitch + 1e-6 && fabs(span_lo) < 0.005 * pitch,
            "thread phase %.2e..%.2e", span_lo, span_hi);
    CHECK(fabs(out.pos.tran.x - 20) < 1e-6 && fabs(out.pos.tran.z + 40) < 1e-6, "thread end");
}

/* G33.1: in, reversal, out, back to the start, then a feed on */
static void testTap(double rps, double pitch, double scale, int verbose)
{
    EmcPose p0 = xyz(0, 0, 10), p1 = xyz(0, 0, 0), top = xyz(0, 0, -5);
    EmcPose bot = xyz(0, 0, -25), p3 = xyz(10, 0, -5);
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    double zmin = 1e9, zmax = -1e9, ph_lo = 1e9, ph_hi = -1e9;
    int tapping = 0, reversals = 0, last_id = 0, last_sync = 0;
    double cmd0, last_z = 0;
    memset(&l, 0, sizeof(l));
    memset(&sp, 0, sizeof(sp));
    sp.cmd = sp.speed = rps;
    sp.rate = 80;
    cmd0 = sp.cmd;
    scReset(&p0);
    axesInit();
    lineMove(&m, &p0, &top, 1, 100);
    CHECK(scAddMove(&m) == 0, "tap add 1");
    lineMove(&m, &top, &bot, 2, 0);
    m.kind = SC_MOVE_TAP;
    m.sync = TC_SYNC_POSITION;
    m.uu_per_rev = pitch;
    m.atspeed = 1;
    m.tap_scale = scale;
    CHECK(scAddMove(&m) == 0, "tap add 2");
    lineMove(&m, &top, &p3, 3, 100);
    CHECK(scAddMove(&m) == 0, "tap add 3");
    (void)p1;
    spindleIn(&in);
    for (c = 0; c < 400000; c++) {
        double before = sp.cmd;
        spStep(DT);
        if (last_id == 2 && last_sync && last_z < -6.0) {
            /* following the spindle, in and out: z = -5 - pitch * revs */
            double ph = last_z + 5.0 + pitch * sp.pos;
            if (tapping) {
                ph_lo = fmin(ph_lo, ph);
                ph_hi = fmax(ph_hi, ph);
            }
            tapping = 1;
        }
        scCycle(&in, &out);
        if (sp.cmd != before) {
            reversals++;
        }
        limStep(&l, &out.pos, VMAX, AMAX, JMAX);
        if (out.id == 2) {
            zmin = fmin(zmin, out.pos.tran.z);
            zmax = fmax(zmax, out.pos.tran.z);
        }
        last_id = out.id;
        last_sync = out.spindle_sync;
        last_z = out.pos.tran.z;
        if (out.done && c > 10) {
            break;
        }
    }
    if (verbose) {
        printf("tap %.1f rps pitch %.2f scale %.1f: v %.4f a %.4f j %.4f z %.4f..%.4f phase %.2e..%.2e\n",
                rps, pitch, scale, l.rv, l.ra, l.rj, zmin, zmax, ph_lo, ph_hi);
    }
    CHECK(c < 400000, "tap did not finish");
    CHECK(reversals == 2 && fabs(sp.cmd - cmd0) < 1e-9, "tap reversed %d times, spindle %g",
            reversals, sp.cmd);
    CHECK(l.rv <= 1.0 + 1e-6 && l.ra <= 1.0 + 1e-4 && l.rj <= 1.0 + 1e-3,
            "tap limits v %.4f a %.4f j %.4f", l.rv, l.ra, l.rj);
    CHECK(zmin <= -25.0 + 1e-9 && zmax > -5.0, "tap z %.4f..%.4f", zmin, zmax);
    CHECK(ph_hi - ph_lo < 0.01 * pitch, "tap phase %.2e..%.2e", ph_lo, ph_hi);
    CHECK(fabs(out.pos.tran.x - 10) < 1e-6 && fabs(out.pos.tran.z + 5) < 1e-6,
            "tap: the move after it ends at %g %g", out.pos.tran.x, out.pos.tran.z);
}

/* a joint interpolated move between two feeds: the joints on a line in
 * joint space within the limits along it, the chord reported */
static void testJoint(int verbose)
{
    EmcPose p0 = xyz(0, 0, 0), p1 = xyz(10, 0, 0), p2 = xyz(10, 20, 0), p3 = xyz(0, 20, 0);
    sc_move_in m;
    sc_cycle_in in;
    sc_cycle_out out;
    long c;
    int i, ends = 0, during = 0;
    double jh[3][EMCMOT_MAX_JOINTS], rv = 0, ra = 0, rj = 0, off = 0;
    int nh = 0;
    double js[6] = {0, 0, 0, 0, 0, 0}, je[6] = {30, -60, 10, 90, 0, 45};
    double len = 0, JV = 50, JA = 400, JJ = 8000;
    for (i = 0; i < 6; i++) {
        len += (je[i] - js[i]) * (je[i] - js[i]);
    }
    len = sqrt(len);
    scReset(&p0);
    axesInit();
    lineMove(&m, &p0, &p1, 1, 100);
    CHECK(scAddMove(&m) == 0, "joint add 1");
    memset(&m, 0, sizeof(m));
    m.kind = SC_MOVE_JOINT;
    m.id = 2;
    m.indexer_jnum = -1;
    m.term_cond = TC_TERM_COND_PARABOLIC;
    m.njoints = 6;
    memcpy(m.jstart, js, sizeof(js));
    memcpy(m.jend, je, sizeof(je));
    m.geom.type = SC_LINE;
    scVecFromPose(&m.geom.p0, &p1);
    scVecFromPose(&m.geom.p1, &p2);
    m.geom.L = len;
    for (i = 0; i < SC_NAX; i++) {
        m.geom.g.v[i] = (m.geom.p1.v[i] - m.geom.p0.v[i]) / len;
    }
    m.vel = 0;
    m.ini_maxvel = JV;
    m.jv = JV;
    m.ja = JA;
    m.jj = JJ;
    CHECK(scAddMove(&m) == 0, "joint add 2");
    CHECK(scJointMoves() == 1, "joint count %d", scJointMoves());
    lineMove(&m, &p2, &p3, 3, 100);
    CHECK(scAddMove(&m) == 0, "joint add 3");
    spindleIn(&in);
    for (c = 0; c < 100000; c++) {
        scCycle(&in, &out);
        if (out.joint_end_valid) {
            ends++;
            for (i = 0; i < 6; i++) {
                CHECK(fabs(out.joint_end[i] - je[i]) < 1e-9, "joint end %d", i);
            }
        }
        if (out.njoints > 0) {
            double f;
            CHECK(out.njoints == 6, "joints %d", out.njoints);
            during++;
            /* on the line between the ends */
            f = (out.joints[0] - js[0]) / (je[0] - js[0]);
            for (i = 1; i < 6; i++) {
                off = fmax(off, fabs(out.joints[i] - (js[i] + f * (je[i] - js[i]))));
            }
            memmove(jh[1], jh[0], 2 * sizeof(jh[0]));
            /* speed along the joint space line */
            double d = 0;
            for (i = 0; i < 6; i++) {
                d += (out.joints[i] - js[i]) * (out.joints[i] - js[i]);
            }
            jh[0][0] = sqrt(d);
            if (++nh >= 3) {
                double v = (jh[0][0] - jh[1][0]) / DT, a = (jh[0][0] - 2 * jh[1][0] + jh[2][0]) / (DT * DT);
                rv = fmax(rv, fabs(v) / JV);
                ra = fmax(ra, fabs(a) / JA);
            }
        } else {
            nh = 0;
        }
        if (out.done && c > 10) {
            break;
        }
    }
    (void)rj;
    if (verbose) {
        printf("joint: %d cycles, v %.4f a %.4f, off the line %.2e\n", during, rv, ra, off);
    }
    CHECK(ends == 1, "joint ends reported %d times", ends);
    CHECK(during > 100, "joint move took %d cycles", during);
    CHECK(rv <= 1.0 + 1e-6 && ra <= 1.0 + 1e-3, "joint limits v %.4f a %.4f", rv, ra);
    CHECK(off < 1e-9, "joints off the line %g", off);
    CHECK(scJointMoves() == 0, "joint count after %d", scJointMoves());
    CHECK(fabs(out.pos.tran.x) < 1e-6 && fabs(out.pos.tran.y - 20) < 1e-6, "joint: end");
}

/* run a program, back over part of it, forwards again to the end: the
 * motion stays on the path and within the limits all the way */
static void testReverse(char const *name, int feed, int verbose)
{
    EmcPose start;
    sc_cycle_in in;
    sc_cycle_out out;
    lim l;
    long c;
    int i, next = 0, phase = 0, stops = 0;
    double scale = 1.0, dev = 0.0, back = 0.0;
    EmcPose last, prev;
    memset(&l, 0, sizeof(l));
    memset(&start, 0, sizeof(start));
    scReset(&start);
    axesInit();
    last = start;
    prev = start;
    spindleIn(&in);
    long t_rev = 0;
    for (c = 0; c < 2000000; c++) {
        if (next < nprog && !scQueueFull()) {
            cmd const *cm = &prog[next];
            sc_move_in m;
            memset(&m, 0, sizeof(m));
            int bad = cm->arc ? scGeomArc(&m.geom, &last, &cm->end, &cm->center, &cm->normal, cm->turn)
                : scGeomLine(&m.geom, &last, &cm->end);
            if (!bad) {
                m.id = next + 1;
                m.canon_type = 2;
                m.indexer_jnum = -1;
                m.term_cond = cm->term;
                m.tolerance = cm->tol;
                m.vel = cm->F;
                m.ini_maxvel = VMAX;
                CHECK(scAddMove(&m) == 0, "%s: add %d", name, next);
                last = cm->end;
            }
            next++;
        }
        if (feed == 2 && c % 250 == 0) {
            scale = urand(0.2, 1.8);
        }
        in.feed_scale = scale;
        /* forwards, a feed hold, backwards, a hold, forwards to the end */
        if (phase == 0 && c == 1500) {
            phase = 1;
        }
        in.pausing = phase == 1 || phase == 3;
        if ((phase == 1 || phase == 3) && out.v == 0.0 && out.a == 0.0) {
            CHECK(scSetReverse(phase == 1) == 0, "%s: direction", name);
            if (phase == 1) {
                t_rev = c;
            }
            phase++;
        }
        if (phase == 2 && c - t_rev > 1200 + 400 * (feed == 2)) {
            phase = 3;
        }
        scCycle(&in, &out);
        if (phase == 2 && out.v == 0.0 && c - t_rev > 5) {
            stops++;
        }
        limStep(&l, &out.pos, VMAX, AMAX, JMAX);
        if (phase == 2 || phase == 3) {
            back += hypot(out.pos.tran.x - prev.tran.x, out.pos.tran.y - prev.tran.y);
        }
        prev = out.pos;
        /* on the path: no further from the programmed polyline than its
         * blend tolerance (only lines in these programs) */
        {
            double best = 1e9;
            EmcPose a = start;
            for (i = 0; i < nprog; i++) {
                EmcPose b = prog[i].end;
                double dx = b.tran.x - a.tran.x, dy = b.tran.y - a.tran.y;
                double L2 = dx * dx + dy * dy, u = 0;
                if (L2 > 0) {
                    u = ((out.pos.tran.x - a.tran.x) * dx + (out.pos.tran.y - a.tran.y) * dy) / L2;
                }
                u = fmax(0, fmin(1, u));
                double ex_ = a.tran.x + u * dx - out.pos.tran.x, ey = a.tran.y + u * dy - out.pos.tran.y;
                best = fmin(best, sqrt(ex_ * ex_ + ey * ey));
                a = b;
            }
            dev = fmax(dev, best);
        }
        if (phase == 4 && next >= nprog && out.done) {
            break;
        }
    }
    if (verbose) {
        printf("reverse %-10s feed%d: v %.4f a %.4f j %.4f dev %.4f, %.2f mm back, %d stopped\n",
                name, feed, l.rv, l.ra, l.rj, dev, back, stops);
    }
    CHECK(c < 2000000, "%s: reverse did not finish", name);
    CHECK(phase == 4, "%s: reverse phase %d", name, phase);
    CHECK(l.rv <= 1.0 + 1e-6 && l.ra <= 1.0 + 1e-4 && l.rj <= 1.0 + 1e-3,
            "%s reverse: v %.4f a %.4f j %.4f", name, l.rv, l.ra, l.rj);
    CHECK(dev < 0.06, "%s reverse: %.4f off the path", name, dev);
    CHECK(back > 5.0, "%s reverse: only %.3f mm back", name, back);
    CHECK(fabs(out.pos.tran.x - last.tran.x) < 1e-6 && fabs(out.pos.tran.y - last.tran.y) < 1e-6,
            "%s reverse: ends off", name);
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
    testThread(10, 1.5, 0, 0, verbose);
    testThread(25, 2.0, 0.5, 0, verbose);
    testThread(8, 1.0, 0.25, 1, verbose);
    testTap(8, 1.5, 1.0, verbose);
    testTap(15, 1.0, 2.0, verbose);
    testJoint(verbose);
    for (f = 1; f <= 2; f++) {
        zigzag();
        testReverse("zigzag", f, verbose);
        square();
        testReverse("square", f, verbose);
        chords(20, 0.2, 100, 0.01);
        testReverse("chords", f, verbose);
    }
    printf("%s: %d failures, %d dio\n", fails ? "FAIL" : "ok", fails, dio_count);
    return fails != 0;
}
