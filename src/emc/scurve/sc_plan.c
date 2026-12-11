/********************************************************************
* Description: sc_plan.c
*   Queue and per cycle executor of the scurve planner.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifdef RTAPI
#include <rtapi.h>
#include <rtapi_math.h>
#include <rtapi_string.h>
#define sc_print(...) rtapi_print_msg(RTAPI_MSG_ERR, __VA_ARGS__)
#else
#include <math.h>
#include <stdio.h>
#include <string.h>
#define sc_print(...) fprintf(stderr, __VA_ARGS__)
#endif
#include "sc_plan.h"
#include "motion_types.h"

/* queue sizes: a move is at most a blend in SC_BLEND_PARTS pieces and
 * its own piece */
#define SC_MOVES 2048
#define SC_BLEND_PARTS 4
/* a smoothed line: pieces over the first half of it, and its own */
#define SC_SMOOTH_PARTS 2
/* a chain of lines is smoothed over corners up to this turn, between
 * lines no more than this many times longer than the other; its
 * deviation is taken at this many points along a line */
#define SC_CHAIN_ANGLE 0.5
#define SC_CHAIN_RATIO 4.0
#define SC_SMOOTH_SAMPLES 16
/* at least SC_MOVES * (SC_BLEND_PARTS + 1) + 8; powers of two, so that
 * the slot of an index runs on in step when the unsigned index wraps */
#define SC_PIECES 16384
#define SC_RUNS SC_PIECES
#define SC_FULL_MARGIN 60
/* runs ahead the requested feed is looked at */
#define SC_WINDOW 24
/* runs the backward pass updates per cycle at most */
#define SC_HB_BUDGET 256
/* blends take this share of the tolerance */
#define SC_TOL_SHARE 0.95
/* a run takes a piece whose limits are no lower than these shares of
 * its own, and only where that is faster than a knot between them: a
 * lower cap while the run is short, a higher one over a short stretch,
 * short being SC_JOIN_K times the ramp between the two speeds */
#define SC_JOIN_V 0.85
#define SC_JOIN_AJ 0.7
#define SC_JOIN_K 1.0
/* caps within this share of each other count as the same */
#define SC_JOIN_EQ 0.03
/* a profile may end this share of its run past it, to rounding */
#define SC_OVER_END 1e-6

#define SC_BIG 1e30
#define SC_TINY 1e-12
#define SC_NONE 0xffffffffu
/* spindle position samples kept for its speed, and the time they span */
#define SC_RHIST 256
#define SC_RSPAN 0.01
/* and the time they span for the speed a thread follows: the spindle is
 * steady there, and over the short span the encoder's counts and the
 * spindle's own ripple would have the motion chase every cycle's estimate
 * (on a lathe, 4000 counts a revolution at 160 rpm, 10-17 um peak to peak
 * along a 1.5 mm thread against 5 um over this span) */
#define SC_RSPAN_STEADY 0.05
/* position sync: the spindle may be followed this far off, in revolutions,
 * before the tracking is planned again */
#define SC_SYNC_TOL 5e-4
/* or the spindle acceleration changes by this share of the path's */
#define SC_SYNC_ATOL 0.02
/* a spindle the axes cannot keep up with this long is reported */
#define SC_OVERRUN_TIME 0.1
/* the tracking counts as caught up within this share of a revolution,
 * and of the spindle's speed */
#define SC_LOCK_REV 0.01
/* a rigid tap may run on this many revolutions past either end */
#define SC_TAP_OVER 10.0

typedef struct {
    sc_move_in in;
    double h_in, h_out;     /* blend lengths taken from its start and end */
    sc_geom blend;          /* the blend with the move before, if h_in > 0 */
    int jn;                 /* its junction with the move before */
    /* a line in a chain of short ones (chainTry): from us to ue it runs
     * the quintic sg instead, from its line at us with tangent T0 and
     * curvature K0 to its line at ue with T1 and K1 */
    int smooth;
    double us, ue;
    sc_vec P0, P1;          /* where sg starts and ends */
    int inside;             /* it starts inside the corner */
    sc_vec T0, K0, T1, K1;
    sc_geom sg;
    unsigned first;         /* its first piece */
    unsigned own;           /* the piece of its own geometry */
    int dio_done;
} sc_move;

typedef struct {
    unsigned move;
    sc_geom const *geom;
    double u0;              /* parameter of geom at the start of the piece */
    double S0, L;           /* where it starts along the path, and its length */
    double V;               /* speed cap */
    double F;               /* requested feed at 100 % */
    double vls;             /* max velocity slider share, 0 for none */
    double stretch;         /* feed speed per parameter speed, at most */
    double acap;            /* acceleration cap from canon, 0 for none */
    double kr;              /* share of the axis limits the joints leave, 1 for all */
    double jA, jJ;          /* tangential limits the joints leave at V, SC_BIG for none */
    int jbent;              /* the joints' rates change along it */
    sc_bounds b;
    unsigned run;
} sc_piece;

typedef struct {
    unsigned p0, p1;        /* first and last piece */
    double S0, D;
    double V, A, J;
    double F, vls;
    double stretch;
    int sync;
    double upr;
    int stop_in;            /* the motion stops at its start */
    double Hb;              /* highest speed at its start that still stops in time */
    double Hr;              /* the same running backwards */
    double excess;          /* length at its end above its cap */
    int entered;
} sc_run;

static sc_move moves[SC_MOVES];
static sc_piece pieces[SC_PIECES];
static sc_run runs[SC_RUNS];
static unsigned m_head, m_tail, p_head, p_tail, r_head, r_tail;
/* the moves done are kept from m_hist on, as are their pieces and runs,
 * for running back over them: the oldest go when the room is needed */
static unsigned m_hist, p_hist, r_hist;
static sc_axlim axl;
static double max_scale = 1.0;
static EmcPose goal;
static unsigned hb_from = SC_NONE;
/* everything adding a move changes (layOut), to put back if it does not hold */
typedef struct {
    unsigned p_tail, r_tail;
    int have_run;
    sc_run run;
    int have_piece;
    sc_piece piece;
    double h_out;
} sc_saved;
static sc_saved sv;
/* the same for the last move added, to lay it out again (chainTry) */
static struct {
    int valid;
    unsigned mi;
    sc_saved s;
} last_lay;
static int njoint_moves;
/* a joint interpolated move that finished: its end joints, for the status */
static int jend_pending;
static double jend_buf[EMCMOT_MAX_JOINTS];

/* executor modes */
enum {
    EX_PATH = 0,            /* following the planned profile of the run */
    EX_TRACK,               /* following the spindle in a position synchronized run */
    EX_TAP                  /* a rigid tap */
};

enum { TAP_IN, TAP_REVERSING, TAP_OUT, TAP_FINAL_REVERSAL, TAP_PLACE, TAP_HALT };

#if (SC_MOVES & (SC_MOVES - 1)) || (SC_PIECES & (SC_PIECES - 1)) \
    || SC_PIECES < SC_MOVES * (SC_BLEND_PARTS + SC_SMOOTH_PARTS + 1) + 8
#error "SC_MOVES and SC_PIECES must be powers of two, with room for every piece"
#endif
#define MV(i) (&moves[(i) % SC_MOVES])
#define PC(i) (&pieces[(i) % SC_PIECES])
#define RN(i) (&runs[(i) % SC_RUNS])

static struct {
    double s, v, a, j;
    unsigned run;           /* SC_NONE: idle at s */
    unsigned piece;
    unsigned cur_move;
    sc_prof prof;
    double prof_s0, prof_t;
    double cap_planned;     /* requested speed the profile was planned for */
    double hb_planned;      /* speed allowed at the end of the run then */
    int end_bound;          /* that speed or the end of the queue bound it */
    int step_planned;       /* the profile stops at the end of the move, single block */
    int force;              /* the run changed under the profile */
    int waiting;            /* held at the start of a run */
    int mode;
    /* spindle position synchronization: the motion follows
     * sync_s0 + (revs - sync_r0) * sync_upr along the path */
    int synced;             /* the index has been seen */
    int index_wait;         /* an index has been asked for */
    int index_seen;         /* the count was reset since */
    int spindle;
    double sync_s0, sync_r0, sync_upr;
    double revs, revs_prev; /* spindle position this cycle and the one before */
    int have_revs;
    double rdel[SC_RHIST];  /* spindle position changes of the past cycles */
    int rd_n, rd_i;
    double vrev;            /* spindle speed, revolutions per second */
    double vrev_steady;     /* the same over the longer span */
    int bound;              /* the tracking is planned again near the speed bound */
    int locked;             /* the tracking has come within reach of the target */
    double arev_steady;     /* and the acceleration from it */
    double arev;            /* spindle acceleration, revolutions per second squared */
    double trk_tgt0, trk_vt, trk_at; /* the target, its speed and acceleration when the
                                      * tracking was planned */
    double over_t;          /* time the spindle has been too fast */
    int over_done;
    int tap_state;
    int rev_skipped;        /* the last spindle read was left out */
    int atspeed_wait;       /* 1 + the id of a move waiting for at-speed */
    int index_id;           /* the move waiting for the index */
    /* running backwards */
    int rev;
    unsigned rhint;         /* a run near the motion, to look for one from */
    unsigned rev_front;     /* the speeds allowed from here back may be stale */
    int front_set;
    int rebuilding;         /* working them out again before running forwards */
    unsigned rb_r, rb_lo;
    int hr_busy;            /* working out Hr from the oldest run kept on */
    unsigned hr_r, hr_end;
} ex;

static double mn(double a, double b)
{
    return b < a ? b : a;
}

static double mx(double a, double b)
{
    return b > a ? b : a;
}

/* ------------------------------------------------------------ queue */

static double runEnd(sc_run const *r)
{
    return r->S0 + r->D;
}

static double pieceEnd(sc_piece const *p)
{
    return p->S0 + p->L;
}

static double knotCap(unsigned r)
{
    sc_run const *R = RN(r);
    if (R->stop_in) {
        return 0.0;
    }
    if (r != r_head) {
        return mn(R->V, RN(r - 1)->V);
    }
    return R->V;
}

static double hbNext(unsigned r)
{
    return r + 1 == r_tail ? 0.0 : RN(r + 1)->Hb;
}

static double hbCompute(unsigned r)
{
    sc_run const *R = RN(r);
    return mn(knotCap(r), scReachUp(hbNext(r), R->D, R->A, R->J));
}

/* the backward pass: raise the speeds allowed at the run starts from
 * hb_from back, until one does not change. Ones not yet raised are lower
 * than they may be, which is safe to plan with; a drop is carried back at
 * once when the move is added (lowerBack). */
static void hbWork(int budget)
{
    while (hb_from != SC_NONE && budget-- > 0) {
        unsigned r = hb_from;
        if ((int)(r - r_head) < 0 || (int)(r - r_tail) >= 0) {
            hb_from = SC_NONE;
            break;
        }
        double h = hbCompute(r);
        if (h <= RN(r)->Hb * (1.0 + 1e-12)) {
            hb_from = SC_NONE;
            break;
        }
        RN(r)->Hb = h;
        hb_from = r == r_head ? SC_NONE : r - 1;
    }
}

static int kin_seeded;          /* kin_q holds joints near the path */

void scReset(EmcPose const *pos)
{
    /* the machine may be anywhere now: the joints it stands in seed the inverse */
    kin_seeded = 0;
    m_head = m_tail = p_head = p_tail = r_head = r_tail = 0;
    m_hist = p_hist = r_hist = 0;
    hb_from = SC_NONE;
    last_lay.valid = 0;
    njoint_moves = 0;
    jend_pending = 0;
    memset(&ex, 0, sizeof(ex));
    ex.run = SC_NONE;
    ex.piece = SC_NONE;
    ex.cur_move = SC_NONE;
    goal = *pos;
}

void scSetAxisLimits(sc_axlim const *ax)
{
    axl = *ax;
}

void scSetMaxFeedScale(double scale)
{
    max_scale = scale > 0.0 ? scale : 1.0;
}

int scQueueFull(void)
{
    /* the moves done are not given up while the motion may run back */
    return (int)(m_tail - (ex.rev ? m_hist : m_head)) >= SC_MOVES - SC_FULL_MARGIN;
}

int scDepth(void)
{
    return (int)(m_tail - m_head);
}

int scIsMoving(void)
{
    return ex.v != 0.0 || ex.index_wait || ex.atspeed_wait;
}

int scJointMoves(void)
{
    return njoint_moves;
}

void scGoal(EmcPose *pos)
{
    *pos = goal;
}

/* ------------------------------------------------------------ adding */

/* the axis limits times k */
static void axlScaled(double k, sc_axlim *ax)
{
    int i;
    *ax = axl;
    for (i = 0; i < SC_NAX; i++) {
        ax->acc[i] *= k;
        ax->jerk[i] *= k;
    }
}

/* the share of the axis limits the joints leave a line: below 1 where
 * canon lowered its acceleration for a kinematics that is not the
 * identity.  Only a line tells: canon's acceleration for an arc is not the
 * one along it the axes give. */
static double kinsShare(sc_move_in const *in)
{
    sc_bounds mb;
    double A, J;
    if (in->kind == SC_MOVE_JOINT || in->geom.type != SC_LINE || !(in->acc > 0.0)) {
        return 1.0;
    }
    scGeomBounds(&in->geom, 0.0, in->geom.L, &mb);
    scTangentLimits(&axl, &mb, 0.0, &A, &J);
    if (!(A > 0.0) || A >= SC_BIG) {
        return 1.0;
    }
    return in->acc < A * (1.0 - 1e-9) ? in->acc / A : 1.0;
}

/* ---- the joints of a kinematics that is not the identity
 *
 * The joints q(u) = IK(P(u)) along a piece are bounded as the axes are,
 * by their first three derivatives by u. These come from the inverse
 * alone, no Jacobian: at points along the piece, differences of IK over
 * a fixed step EPS in the directions of the path's own derivatives give
 *     q'   = D P'
 *     q''  = D P'' + H(P', P')
 *     q''' = D P''' + 3 H(P', P'') + T(P', P', P')
 * with D v = (IK(P + e v) - IK(P - e v)) / 2e, H(v, v) the second
 * difference, H(v, w) by polarization and T the third difference along
 * P'. The step is fixed rather than a share of the piece, so a short
 * blend is differenced as well as a long line; for a linear kinematics
 * (skew, gantry, corexy) D is exact and H and T vanish. Between the
 * points the bounds grow by how much they change from one to the next. */

/* the difference step, in units of the path (see Unit-dependent constants
 * in the README) */
#define SC_KINS_EPS 0.02
#define SC_KINS_PTS 17          /* points on a piece where the kinematics bends, at most */
/* a move where the kinematics bends is split in this many pieces when
 * their caps differ by more than SC_SPLIT_GAIN, and there is room */
#define SC_SPLIT_PARTS 8
#define SC_SPLIT_GAIN 1.2
/* nor a move shorter than this (units of the path), which is soon over */
#define SC_SPLIT_MIN (50.0 * SC_KINS_EPS)
#define SC_DBL_EPS 2.220446049250313e-16

static sc_kins kin;
static double kin_q[SC_NJ];     /* the seed: the joints at the last point */
static unsigned kin_fail;

/* the last pieces' joint bounds, for when they are laid out again */
#define SC_KINS_CACHE 8
static struct {
    int valid;
    sc_geom g;
    double u0, L;
    double G[SC_NJ], G1[SC_NJ], G2[SC_NJ];
} kcache[SC_KINS_CACHE];
static unsigned kcache_next;


void scSetKins(sc_kins const *k)
{
    if (k && k->n > 0 && k->inverse) {
        int seeded = kin.n == k->n && kin.inverse == k->inverse;
        kin = *k;
        if (kin.n > SC_NJ) {
            kin.n = SC_NJ;
        }
        kin_seeded = kin_seeded && seeded;
        if (!seeded) {
            memset(kcache, 0, sizeof(kcache));
        }
    } else {
        kin.n = 0;
    }
}

unsigned scKinsFailures(void)
{
    return kin_fail;
}

static int kinAt(sc_vec const *P, double s, sc_vec const *v, double *q)
{
    sc_vec x;
    int i;
    for (i = 0; i < SC_NAX; i++) {
        x.v[i] = P->v[i] + s * v->v[i];
    }
    for (i = 0; i < kin.n; i++) {
        q[i] = kin_q[i];
    }
    return kin.inverse(&x, q);
}

static double vecLen2(sc_vec const *v)
{
    double s = 0.0;
    int i;
    for (i = 0; i < SC_NAX; i++) {
        s += v->v[i] * v->v[i];
    }
    return s;
}

/* D v at P, where the joints are q0, and the second difference along v,
 * H(v, v); the step is e along v / |v|, so it is the same however long v */
static int kinDir(sc_vec const *P, double const *q0, sc_vec const *v, double e,
        double *d, double *h)
{
    double qp[SC_NJ], qm[SC_NJ], nv = sqrt(vecLen2(v));
    sc_vec u;
    int i;
    if (!(nv > 0.0)) {
        for (i = 0; i < kin.n; i++) {
            d[i] = 0.0;
            if (h) {
                h[i] = 0.0;
            }
        }
        return 0;
    }
    for (i = 0; i < SC_NAX; i++) {
        u.v[i] = v->v[i] / nv;
    }
    if (kinAt(P, e, &u, qp) != 0 || kinAt(P, -e, &u, qm) != 0) {
        return -1;
    }
    for (i = 0; i < kin.n; i++) {
        d[i] = nv * (qp[i] - qm[i]) / (2.0 * e);
        if (h) {
            h[i] = nv * nv * (qp[i] - 2.0 * q0[i] + qm[i]) / (e * e);
        }
    }
    return 0;
}

static int vecZero(sc_vec const *v)
{
    int i;
    for (i = 0; i < SC_NAX; i++) {
        if (fabs(v->v[i]) > SC_TINY) {
            return 0;
        }
    }
    return 1;
}

/* q', q'' and q''' at u */
static int kinPoint(sc_geom const *g, double u, double *q1, double *q2, double *q3, int *bent,
        int probe)
{
    sc_vec P, d1, d2, d3, w;
    double q0[SC_NJ], hv[SC_NJ], t[SC_NJ], a[SC_NJ], b[SC_NJ];
    double e = SC_KINS_EPS, scale = 1.0;
    int i;
    scGeomEval3(g, u, &P, &d1, &d2, &d3);
    for (i = 0; i < kin.n; i++) {
        q0[i] = kin_q[i];
    }
    if (kin.inverse(&P, q0) != 0) {
        return -1;
    }
    for (i = 0; i < kin.n; i++) {
        kin_q[i] = q0[i];
        scale = mx(scale, fabs(q0[i]));
    }
    /* q', H(P', P') and T(P', P', P') from points e and 2e out along P' */
    {
        double q2p[SC_NJ], q2m[SC_NJ], qp[SC_NJ], qm[SC_NJ];
        if (kinAt(&P, e, &d1, qp) != 0 || kinAt(&P, -e, &d1, qm) != 0
                || kinAt(&P, 2.0 * e, &d1, q2p) != 0 || kinAt(&P, -2.0 * e, &d1, q2m) != 0) {
            return -1;
        }
        for (i = 0; i < kin.n; i++) {
            q1[i] = (qp[i] - qm[i]) / (2.0 * e);
            hv[i] = (qp[i] - 2.0 * q0[i] + qm[i]) / (e * e);
            t[i] = (q2p[i] - 2.0 * qp[i] + 2.0 * qm[i] - q2m[i]) / (2.0 * e * e * e);
        }
    }
    /* what rounding leaves of the differences, as nothing */
    for (i = 0; i < kin.n; i++) {
        double n2 = 64.0 * SC_DBL_EPS * scale / (e * e);
        double n3 = 64.0 * SC_DBL_EPS * scale / (e * e * e);
        if (fabs(hv[i]) < n2) {
            hv[i] = 0.0;
        }
        if (fabs(t[i]) < n3) {
            t[i] = 0.0;
        }
        q2[i] = hv[i];
        q3[i] = t[i];
        if (hv[i] != 0.0 || t[i] != 0.0) {
            *bent = 1;
        }
    }
    if (probe && !*bent) {
        /* q' is all a probe that finds no bend needs */
        return 0;
    }
    if (!vecZero(&d2)) {
        double d[SC_NJ];
        /* D P'' and 3 H(P', P'') = 3/4 (H(P'+P'') - H(P'-P'')) */
        if (kinDir(&P, q0, &d2, e, d, 0) != 0) {
            return -1;
        }
        for (i = 0; i < SC_NAX; i++) {
            w.v[i] = d1.v[i] + d2.v[i];
        }
        if (kinDir(&P, q0, &w, e, b, a) != 0) {
            return -1;
        }
        for (i = 0; i < SC_NAX; i++) {
            w.v[i] = d1.v[i] - d2.v[i];
        }
        if (kinDir(&P, q0, &w, e, b, t) != 0) {
            return -1;
        }
        for (i = 0; i < kin.n; i++) {
            double hx = 0.75 * (a[i] - t[i]);
            if (fabs(hx) < 3.0 * 64.0 * SC_DBL_EPS * scale / (e * e)
                    * (vecLen2(&d1) + vecLen2(&d2))) {
                hx = 0.0;
            }
            if (hx != 0.0) {
                *bent = 1;
            }
            q2[i] += d[i];
            q3[i] += hx;
        }
    }
    if (!vecZero(&d3)) {
        double d[SC_NJ];
        if (kinDir(&P, q0, &d3, e, d, 0) != 0) {
            return -1;
        }
        for (i = 0; i < kin.n; i++) {
            q3[i] += d[i];
        }
    }
    return 0;
}

/* Where the kinematics is linear over a piece, D is the same all along it
 * and q(u) = D P(u): the joints run the piece's own line, quintic or arc
 * with D applied to what defines it, whose bounds come as exactly as the
 * axes' do. D is taken at the middle. */
static int kinLinear(sc_geom const *g, double u0, double L, double *G, double *G1, double *G2)
{
    sc_vec P, v;
    double q0[SC_NJ], d[SC_NJ];
    double e = SC_KINS_EPS;
    int i, m;
    scGeomEval(g, u0 + 0.5 * L, &P, 0, 0);
    for (i = 0; i < kin.n; i++) {
        q0[i] = kin_q[i];
    }
    if (kin.inverse(&P, q0) != 0) {
        return -1;
    }
    if (g->type == SC_LINE) {
        if (kinDir(&P, q0, &g->g, e, d, 0) != 0) {
            return -1;
        }
        for (i = 0; i < kin.n; i++) {
            G[i] = fabs(d[i]);
            G1[i] = G2[i] = 0.0;
        }
        return 0;
    }
    if (g->type == SC_QUINTIC) {
        /* the joints' quintic, up to nine at a time */
        double c[6][SC_NJ];
        int j0;
        for (i = 0; i < kin.n; i++) {
            c[0][i] = 0.0;
        }
        for (m = 1; m < 6; m++) {
            for (i = 0; i < SC_NAX; i++) {
                v.v[i] = g->c[m][i];
            }
            if (kinDir(&P, q0, &v, e, c[m], 0) != 0) {
                return -1;
            }
        }
        for (j0 = 0; j0 < kin.n; j0 += SC_NAX) {
            sc_geom jg = *g;
            sc_bounds b;
            for (m = 0; m < 6; m++) {
                for (i = 0; i < SC_NAX; i++) {
                    jg.c[m][i] = j0 + i < kin.n ? c[m][j0 + i] : 0.0;
                }
            }
            scGeomBounds(&jg, u0, u0 + L, &b);
            for (i = 0; i < SC_NAX && j0 + i < kin.n; i++) {
                G[j0 + i] = b.G.v[i];
                G1[j0 + i] = b.G1.v[i];
                G2[j0 + i] = b.G2.v[i];
            }
        }
        return 0;
    }
    {
        /* an arc: XYZ turn in the plane of rTan and rPerp and rise along
         * rHelix, the other axes run straight */
        double A[SC_NJ], B[SC_NJ], C[SC_NJ], E[SC_NJ];
        double k = g->angle / g->L;
        double R = g->radius;
        double rmax = R + mx(0.0, g->spiral);
        double rp = fabs(g->spiral / g->angle);
        PmCartesian const *xyz[3] = {&g->rTan, &g->rPerp, &g->rHelix};
        double *out[3] = {A, B, C};
        for (m = 0; m < 3; m++) {
            memset(&v, 0, sizeof(v));
            v.v[0] = xyz[m]->x;
            v.v[1] = xyz[m]->y;
            v.v[2] = xyz[m]->z;
            if (kinDir(&P, q0, &v, e, out[m], 0) != 0) {
                return -1;
            }
        }
        v = g->g;
        v.v[0] = v.v[1] = v.v[2] = 0.0;
        if (kinDir(&P, q0, &v, e, E, 0) != 0) {
            return -1;
        }
        for (i = 0; i < kin.n; i++) {
            double mm = sqrt(A[i] * A[i] + B[i] * B[i]) / R;
            G[i] = k * (rp * mm + rmax * mm + fabs(C[i]) / g->angle) + fabs(E[i]);
            G1[i] = k * k * (2.0 * rp * mm + rmax * mm);
            G2[i] = k * k * k * (3.0 * rp * mm + rmax * mm);
        }
        return 0;
    }
}

static int jointBoundsOf(sc_geom const *g, double u0, double L, double *G, double *G1, double *G2);

static int jointBounds(sc_geom const *g, double u0, double L, double *G, double *G1, double *G2)
{
    int c, i;
    for (c = 0; c < SC_KINS_CACHE; c++) {
        if (kcache[c].valid && kcache[c].u0 == u0 && kcache[c].L == L
                && memcmp(&kcache[c].g, g, sizeof(*g)) == 0) {
            for (i = 0; i < kin.n; i++) {
                G[i] = kcache[c].G[i];
                G1[i] = kcache[c].G1[i];
                G2[i] = kcache[c].G2[i];
            }
            return 0;
        }
    }
    if (jointBoundsOf(g, u0, L, G, G1, G2) != 0) {
        return -1;
    }
    c = kcache_next++ % SC_KINS_CACHE;
    kcache[c].valid = 1;
    kcache[c].g = *g;
    kcache[c].u0 = u0;
    kcache[c].L = L;
    for (i = 0; i < kin.n; i++) {
        kcache[c].G[i] = G[i];
        kcache[c].G1[i] = G1[i];
        kcache[c].G2[i] = G2[i];
    }
    return 0;
}

/* bounds of |q'|, |q''| and |q'''| over [u0, u0 + L] of g: exact where the
 * kinematics shows no bend in the middle of the piece, else from points
 * along it */
static int jointBoundsOf(sc_geom const *g, double u0, double L, double *G, double *G1, double *G2)
{
    static double kq1[SC_KINS_PTS][SC_NJ], kq2[SC_KINS_PTS][SC_NJ], kq3[SC_KINS_PTS][SC_NJ];
    double q1[SC_NJ], q2[SC_NJ], q3[SC_NJ];
    int n, k, i, bent = 0;
    if (!kin_seeded) {
        sc_vec P;
        for (i = 0; i < kin.n; i++) {
            kin_q[i] = 0.0;
        }
        if (kin.seed) {
            kin.seed(kin_q);
        }
        scGeomEval(g, u0, &P, 0, 0);
        if (kin.inverse(&P, kin_q) != 0) {
            return -1;
        }
        kin_seeded = 1;
    }
    /* the middle tells whether it bends */
    if (kinPoint(g, u0 + 0.5 * L, q1, q2, q3, &bent, 1) != 0) {
        kin_seeded = 0;
        return -1;
    }
    if (!bent && g->type == SC_LINE) {
        /* q' = D P' all along it, which the probe found */
        for (i = 0; i < kin.n; i++) {
            G[i] = fabs(q1[i]);
            G1[i] = G2[i] = 0.0;
        }
        return 0;
    }
    if (!bent) {
        if (kinLinear(g, u0, L, G, G1, G2) != 0) {
            kin_seeded = 0;
            return -1;
        }
        return 0;
    }
    /* a bend: points until q' changes by no more than a quarter from one
     * to the next; between them a bound grows by h^2/8 times the next
     * derivative, as far as a peak between two points can rise */
    n = 5;
    for (i = 0; i < kin.n; i++) {
        kq1[2][i] = q1[i];
        kq2[2][i] = q2[i];
        kq3[2][i] = q3[i];
    }
    for (k = 0; k < n; k++) {
        if (k != 2 && kinPoint(g, u0 + L * k / (n - 1), kq1[k], kq2[k], kq3[k], &bent, 0) != 0) {
            kin_seeded = 0;
            return -1;
        }
    }
    while (2 * n - 1 <= SC_KINS_PTS) {
        double worst = 0.0;
        for (i = 0; i < kin.n; i++) {
            double m1 = 0.0, c1 = 0.0;
            for (k = 0; k < n; k++) {
                m1 = mx(m1, fabs(kq1[k][i]));
                if (k > 0) {
                    c1 = mx(c1, fabs(kq1[k][i] - kq1[k - 1][i]));
                }
            }
            if (m1 > SC_TINY) {
                worst = mx(worst, c1 / m1);
            }
        }
        if (worst <= 0.25) {
            break;
        }
        /* twice as many: the points so far to the even places */
        for (k = n - 1; k > 0; k--) {
            memcpy(kq1[2 * k], kq1[k], sizeof(kq1[k]));
            memcpy(kq2[2 * k], kq2[k], sizeof(kq2[k]));
            memcpy(kq3[2 * k], kq3[k], sizeof(kq3[k]));
        }
        n = 2 * n - 1;
        for (k = 1; k < n; k += 2) {
            if (kinPoint(g, u0 + L * k / (n - 1), kq1[k], kq2[k], kq3[k], &bent, 0) != 0) {
                kin_seeded = 0;
                return -1;
            }
        }
    }
    {
        double h = L / (n - 1);
        for (i = 0; i < kin.n; i++) {
            double m1 = 0.0, m2 = 0.0, m3 = 0.0, c3 = 0.0;
            for (k = 0; k < n; k++) {
                m1 = mx(m1, fabs(kq1[k][i]));
                m2 = mx(m2, fabs(kq2[k][i]));
                m3 = mx(m3, fabs(kq3[k][i]));
                if (k > 0) {
                    c3 = mx(c3, fabs(kq3[k][i] - kq3[k - 1][i]));
                }
            }
            G2[i] = m3 + c3;
            G1[i] = m2 + h * c3 / 8.0;
            G[i] = m1 + h * h / 8.0 * G2[i];
        }
    }
    return 0;
}

/* the joints' speed cap of a piece, and their tangential limits at it */
static void jointLimits(sc_piece *p, sc_move_in const *in, double kr)
{
    double G[SC_NJ], G1[SC_NJ], G2[SC_NJ], acc[SC_NJ], jerk[SC_NJ], V;
    int i, curved = 0;
    p->jA = p->jJ = SC_BIG;
    p->jbent = 0;
    if (kin.n <= 0 || in->kind == SC_MOVE_JOINT || p->L <= 0.0) {
        return;
    }
    if (jointBounds(p->geom, p->u0, p->L, G, G1, G2) != 0) {
        kin_fail++;
        return;
    }
    for (i = 0; i < kin.n; i++) {
        acc[i] = kin.acc[i] * kr;
        jerk[i] = kin.jerk[i] * kr;
        if (G1[i] > SC_TINY || G2[i] > SC_TINY) {
            curved = 1;
        }
    }
    p->jbent = curved;
    V = scSpeedCapN(kin.n, kin.vel, acc, jerk, G, G1, G2, axl.curve_scale);
    p->V = mn(p->V, V);
    scTangentLimitsN(kin.n, acc, jerk, G, G1, G2, curved || p->b.curved, p->V, &p->jA, &p->jJ);
}

static double pieceCap(sc_move_in const *in, sc_bounds const *b, double stretch, double kr)
{
    sc_axlim ax;
    axlScaled(kr, &ax);
    double V = mn(scSpeedCap(&ax, b),
            in->ini_maxvel > 0.0 ? in->ini_maxvel / stretch : SC_BIG);
    if (in->sync == TC_SYNC_NONE && in->vel > 0.0) {
        V = mn(V, in->vel * max_scale / stretch);
    }
    return V;
}

static unsigned newPiece(unsigned mi, sc_geom const *g, double u0, double L, double S0,
        sc_move_in const *a, sc_move_in const *b)
{
    sc_piece *p = PC(p_tail);
    p->move = mi;
    p->geom = g;
    p->u0 = u0;
    p->L = L;
    p->S0 = S0;
    scGeomBounds(g, u0, u0 + L, &p->b);
    p->stretch = scGeomStretch(g, u0, u0 + L);
    /* a corner blend keeps its curvature to what the joints of both
     * moves leave, as their straight parts keep to canon's cap */
    p->kr = mn(kinsShare(a), b ? kinsShare(b) : 1.0);
    p->V = pieceCap(a, &p->b, p->stretch, p->kr);
    p->F = a->vel;
    p->vls = a->vlimit_scale;
    p->acap = a->acc > 0.0 ? a->acc / p->stretch : 0.0;
    if (a->kind == SC_MOVE_JOINT) {
        /* the joint limits along the joint space length, from motion */
        p->stretch = 1.0;
        p->V = a->vel > 0.0 ? mn(a->jv, a->vel * max_scale) : a->jv;
        if (!(a->vel > 0.0)) {
            p->F = a->jv;
        }
    }
    if (b) {
        p->V = mn(p->V, pieceCap(b, &p->b, p->stretch, p->kr));
        p->F = mn(p->F, b->vel);
        if (b->acc > 0.0 && (p->acap <= 0.0 || b->acc / p->stretch < p->acap)) {
            p->acap = b->acc / p->stretch;
        }
        if (b->vlimit_scale > 0.0 && (p->vls <= 0.0 || b->vlimit_scale < p->vls)) {
            p->vls = b->vlimit_scale;
        }
    }
    jointLimits(p, a, p->kr);
    return p_tail++;
}

static void runLimitsOf(sc_piece const *p, double V, double *A, double *J)
{
    sc_move_in const *in = &MV(p->move)->in;
    if (in->kind == SC_MOVE_JOINT) {
        *A = in->ja;
        *J = in->jj;
        return;
    }
    sc_axlim ax;
    axlScaled(p->kr, &ax);
    scTangentLimits(&ax, &p->b, V, A, J);
    /* the joints', taken at the piece's cap, which is no lower than V */
    *A = mn(*A, p->jA);
    *J = mn(*J, p->jJ);
    if (p->acap > 0.0 && *A > p->acap) {
        /* canon's cap for the joints of the kinematics: the jerk comes
         * down with it, which keeps the profile's shape */
        *J *= p->acap / *A;
        *A = p->acap;
    }
}

static void newRun(unsigned pi, int stop_in)
{
    sc_piece *p = PC(pi);
    sc_run *R = RN(r_tail);
    sc_move const *m = MV(p->move);
    memset(R, 0, sizeof(*R));
    R->p0 = R->p1 = pi;
    R->S0 = p->S0;
    R->D = p->L;
    R->V = p->V;
    runLimitsOf(p, R->V, &R->A, &R->J);
    R->F = p->F;
    R->vls = p->vls;
    R->stretch = p->stretch;
    R->sync = m->in.sync;
    R->upr = m->in.uu_per_rev;
    R->stop_in = stop_in;
    R->Hb = 0.0;
    p->run = r_tail;
    r_tail++;
}

/* try to take piece pi into the last run */
static int joinRun(unsigned pi)
{
    if (r_tail == r_head) {
        return 0;
    }
    sc_run *R = RN(r_tail - 1);
    sc_piece *p = PC(pi);
    sc_move const *m = MV(p->move);
    if (R->entered || R->sync != m->in.sync || R->upr != m->in.uu_per_rev) {
        return 0;
    }
    double V = mn(R->V, p->V);
    double A, J;
    runLimitsOf(p, V, &A, &J);
    if (A < SC_JOIN_AJ * R->A || J < SC_JOIN_AJ * R->J) {
        return 0;
    }
    if (p->V < SC_JOIN_V * R->V) {
        return 0;
    }
    double Am = mn(A, R->A), Jm = mn(J, R->J);
    if (fabs(p->V - R->V) <= SC_JOIN_EQ * R->V) {
        /* as good as the same cap: a run of its own would start and end
         * with no acceleration for next to nothing */
        R->excess = 0.0;
    } else if (p->V < R->V * (1.0 - 1e-9)) {
        /* a lower cap slows the whole run down: only worth it while the
         * run is shorter than slowing down for the piece and back up */
        if (R->D > SC_JOIN_K * scRamp(p->V, 0.0, R->V, Am, Jm, 0)) {
            return 0;
        }
        R->excess = 0.0;
    } else if (p->V > R->V * (1.0 + 1e-9)) {
        /* a higher cap is wasted in the run: only while the stretch above
         * the run's speed is too short to speed up and back down in */
        double l = SC_JOIN_K * scRamp(R->V, 0.0, mn(p->V, R->V / SC_JOIN_V), Am, Jm, 0);
        if (R->excess + p->L > l) {
            return 0;
        }
        R->excess += p->L;
    } else {
        R->excess = 0.0;
    }
    R->V = V;
    R->A = mn(R->A, A);
    R->J = mn(R->J, J);
    R->F = mn(R->F, p->F);
    R->stretch = mx(R->stretch, p->stretch);
    if (p->vls > 0.0 && (R->vls <= 0.0 || p->vls < R->vls)) {
        R->vls = p->vls;
    }
    R->D += p->L;
    R->p1 = pi;
    p->run = r_tail - 1;
    return 1;
}

static void placePiece(unsigned pi, int stop_in, int may_join)
{
    if (stop_in || !may_join || !joinRun(pi)) {
        newRun(pi, stop_in);
    }
}

enum { J_STOP, J_STRAIGHT, J_BLEND, J_CHAIN };

static double tangentAngle(sc_geom const *a, sc_geom const *b)
{
    sc_vec da, db;
    double dot = 0.0, na = 0.0, nb = 0.0;
    int i;
    scGeomEval(a, a->L, 0, &da, 0);
    scGeomEval(b, 0.0, 0, &db, 0);
    for (i = 0; i < SC_NAX; i++) {
        dot += da.v[i] * db.v[i];
        na += da.v[i] * da.v[i];
        nb += db.v[i] * db.v[i];
    }
    if (na <= 0.0 || nb <= 0.0) {
        return M_PI;
    }
    double c = dot / sqrt(na * nb);
    return acos(mx(-1.0, mn(1.0, c)));
}

/* the blend from h before the end of pm, along the quintic it runs if
 * smoothed, to h into m */
static void blendGeom(sc_move const *pm, sc_move const *m, double h, sc_geom *q)
{
    sc_vec p0, d0, dd0, p1, d1, dd1;
    double u = pm->in.geom.L - h;
    if (pm->smooth && u >= pm->us && u < pm->ue) {
        scGeomEval(&pm->sg, u - pm->us, &p0, &d0, &dd0);
    } else {
        scGeomEval(&pm->in.geom, u, &p0, &d0, &dd0);
    }
    scGeomEval(&m->in.geom, h, &p1, &d1, &dd1);
    scGeomQuintic(q, 2.0 * h, &p0, &d0, &dd0, &p1, &d1, &dd1);
}

static double blendDev(sc_move const *pm, sc_move const *m, double h)
{
    sc_geom q;
    blendGeom(pm, m, h, &q);
    return scBlendDeviation(&q, &pm->in.geom, pm->in.geom.L - h, &m->in.geom, h);
}

static double quarterTurn(sc_geom const *g)
{
    if (g->type != SC_ARC || g->angle <= 0.5 * M_PI) {
        return SC_BIG;
    }
    return g->L * 0.5 * M_PI / g->angle;
}

/* the longest blend within the tolerance, no longer than hmax */
static double blendLength(sc_move const *pm, sc_move const *m, double hmax)
{
    double tol = SC_TOL_SHARE * pm->in.tolerance;
    int k;
    if (hmax <= 0.0) {
        return 0.0;
    }
    if (pm->in.tolerance <= 0.0) {
        return hmax;
    }
    double d = blendDev(pm, m, hmax);
    if (d <= tol) {
        return hmax;
    }
    /* regula falsi (Illinois) on d(h) - tol from d(0) = 0: between two
     * lines d is linear in h and the first step lands; it stops at any
     * blend from 97 % of the tolerance up */
    double lo = 0.0, hi = hmax, flo = -tol, fhi = d - tol;
    int side = 0;
    for (k = 0; k < 12; k++) {
        double h = (lo * fhi - hi * flo) / (fhi - flo);
        if (!(h > lo && h < hi)) {
            h = 0.5 * (lo + hi);
        }
        double dh = blendDev(pm, m, h);
        if (dh <= tol * 1.0001 && dh >= 0.97 * tol) {
            return h;
        }
        double f = dh - tol;
        if (f > 0.0) {
            hi = h;
            fhi = f;
            if (side == 1) {
                flo *= 0.5;
            }
            side = 1;
        } else {
            lo = h;
            flo = f;
            if (side == -1) {
                fhi *= 0.5;
            }
            side = -1;
        }
    }
    return lo;
}


/*
 * The pieces move m's own length L0 from S is laid in: one, or where the
 * kinematics bends along it SC_SPLIT_PARTS, when their caps differ enough
 * that a long move would otherwise run at the pace of its slowest point
 * all along. Only with room left in the queue for the moves still to come
 * at their most pieces each.
 */
static int splitParts(unsigned mi, sc_move const *m, double L0, double S)
{
    unsigned pt = p_tail;
    int k, n = SC_SPLIT_PARTS;
    double vmin = SC_BIG, vmax = 0.0;
    unsigned room = SC_PIECES - 8
        - (SC_MOVES - (m_tail - m_hist)) * (SC_BLEND_PARTS + SC_SMOOTH_PARTS + 1);
    if (kin.n <= 0 || m->in.kind == SC_MOVE_JOINT || !(L0 > SC_SPLIT_MIN)
            || p_tail - p_hist + n > room) {
        return 1;
    }
    /* the whole first: bent at all? (it comes from the cache after) */
    newPiece(mi, &m->in.geom, m->h_in, L0, S, &m->in, 0);
    p_tail = pt;
    if (!PC(pt)->jbent) {
        return 1;
    }
    for (k = 0; k < n; k++) {
        newPiece(mi, &m->in.geom, m->h_in + k * L0 / n, L0 / n, S + k * L0 / n, &m->in, 0);
        vmin = mn(vmin, PC(pt + k)->V);
        vmax = mx(vmax, PC(pt + k)->V);
    }
    p_tail = pt;
    return vmax > SC_SPLIT_GAIN * vmin ? n : 1;
}

/* the time of the speed change from v0 to vt at rest acceleration, and its
 * distance in *d */
static double rampTime(double v0, double vt, double A, double J, double *d)
{
    sc_prof p;
    memset(&p, 0, sizeof p);
    *d = scRamp(v0, 0.0, vt, A, J, &p);
    return p.T;
}

/*
 * Whether a corner blend of legs h is quicker than stopping at the corner.
 * With jerk limited, the speed a blend allows falls with the cube root of
 * how fast its curvature changes, and a short blend round a sharp corner
 * is crawled through: at 0.05 mm round a right angle, 50000 mm/s^3 leaves
 * some 6 mm/s, and the crawl costs more than the stop it saves. Both are
 * reckoned from the speed the moves allow next to the corner (no more than
 * they reach from rest over half their length) over the same stretch of
 * path: down to the blend's speed, through it, and up again, against down
 * to rest and up again. A corner with a move that follows the spindle is
 * always blended: the spindle turns on through a stop, and the motion
 * would have to catch up with it after.
 */
/* the feed asked for at a corner; the caps leave room for the override */
static double cornerFeed(sc_move const *pm, sc_move const *m)
{
    return mn(pm->in.vel > 0.0 ? pm->in.vel : SC_BIG, m->in.vel > 0.0 ? m->in.vel : SC_BIG);
}

/* the speed a blend of legs h allows at its slowest part, at the feed
 * asked for, and the time through it at each part's own in *tb; 0 if
 * none */
static double blendCap(sc_move const *pm, sc_move const *m, double h, double *tb)
{
    sc_geom q;
    sc_bounds b;
    double kr = mn(kinsShare(&pm->in), kinsShare(&m->in));
    double F = cornerFeed(pm, m), vb = SC_BIG;
    int k;
    *tb = 0.0;
    blendGeom(pm, m, h, &q);
    for (k = 0; k < SC_BLEND_PARTS; k++) {
        double L = q.L / SC_BLEND_PARTS;
        double st, v;
        scGeomBounds(&q, k * L, (k + 1) * L, &b);
        st = scGeomStretch(&q, k * L, (k + 1) * L);
        v = mn(pieceCap(&pm->in, &b, st, kr), pieceCap(&m->in, &b, st, kr));
        v = mn(v, F);
        if (!(v > 0.0)) {
            return 0.0;
        }
        vb = mn(vb, v);
        *tb += L / v;
    }
    return vb;
}

static int blendPays(sc_move const *pm, sc_move const *m, double h)
{
    sc_bounds b;
    sc_axlim ax;
    sc_piece const *op = PC(pm->own);
    double kr = mn(kinsShare(&pm->in), kinsShare(&m->in));
    double tb, A, J, A2, J2, V, d0, db;
    double F = cornerFeed(pm, m);
    double vb;
    if (pm->in.sync != TC_SYNC_NONE || m->in.sync != TC_SYNC_NONE) {
        return 1;
    }
    vb = blendCap(pm, m, h, &tb);
    if (!(vb > 0.0)) {
        return 0;
    }
    /* the moves next to the corner */
    axlScaled(kr, &ax);
    scGeomBounds(&m->in.geom, 0.0, m->in.geom.L, &b);
    V = mn(op->V, pieceCap(&m->in, &b, scGeomStretch(&m->in.geom, 0.0, m->in.geom.L), kr));
    V = mn(V, F);
    runLimitsOf(op, V, &A, &J);
    scTangentLimits(&ax, &b, V, &A2, &J2);
    A = mn(A, A2);
    J = mn(J, J2);
    if (!(A > 0.0) || !(J > 0.0)) {
        return 1;
    }
    V = mn(V, scReachUp(0.0, 0.5 * mn(op->L, m->in.geom.L), A, J));
    if (vb >= V) {
        return 1;
    }
    double ts = 2.0 * rampTime(V, 0.0, A, J, &d0);
    double tbl = 2.0 * rampTime(V, vb, A, J, &db) + tb;
    /* the same stretch for both: the shorter one cruises the rest at V */
    d0 *= 2.0;
    db = 2.0 * db + 2.0 * h;
    if (d0 > db) {
        tbl += (d0 - db) / V;
    } else {
        ts += (db - d0) / V;
    }
    return tbl < ts;
}

static void save(sc_move const *pm)
{
    sv.p_tail = p_tail;
    sv.r_tail = r_tail;
    sv.have_run = r_tail != r_head;
    if (sv.have_run) {
        sv.run = *RN(r_tail - 1);
    }
    sv.have_piece = pm != 0;
    if (pm) {
        sv.piece = *PC(pm->own);
        sv.h_out = pm->h_out;
    }
}

static void restore(sc_move *pm)
{
    p_tail = sv.p_tail;
    r_tail = sv.r_tail;
    if (sv.have_run) {
        *RN(r_tail - 1) = sv.run;
    }
    if (pm) {
        *PC(pm->own) = sv.piece;
        pm->h_out = sv.h_out;
    }
}

/* runs whose allowed start speed one added move may lower, at most */
#define SC_LOWER_MAX 64

static struct {
    unsigned r;
    double hb;
} lowered[SC_LOWER_MAX];
static int nlowered;

static void unlower(void)
{
    while (nlowered > 0) {
        nlowered--;
        RN(lowered[nlowered].r)->Hb = lowered[nlowered].hb;
    }
}

/*
 * A move added at the end can lower the speed allowed at the start of the
 * old last run lr: a blend shortens that run and is passed at the blend's
 * speed, which can be a little harder than stopping at its end was. Carry
 * the drop back to the run the motion is in, and see that the motion can
 * still keep to it; 0 if so.
 */
static int lowerBack(unsigned lr)
{
    unsigned stop = ex.run != SC_NONE ? ex.run + 1 : r_head;
    unsigned r = lr;
    int reached = r == stop;
    while (r != stop && r != r_head) {
        r--;
        double h = hbCompute(r);
        if (h >= RN(r)->Hb) {
            break;
        }
        if (nlowered == SC_LOWER_MAX) {
            return -1;
        }
        lowered[nlowered].r = r;
        lowered[nlowered].hb = RN(r)->Hb;
        nlowered++;
        RN(r)->Hb = h;
        reached = r == stop;
    }
    if (ex.run != SC_NONE && reached && !ex.rev) {
        /* the end of the run the motion is in has a lower speed allowed:
         * it has to be able to slow down to it */
        sc_run const *R = RN(ex.run);
        double vlow = scReachDown(ex.v, ex.a, runEnd(R) - ex.s, R->A, R->J);
        if (vlow < 0.0 || vlow > hbNext(ex.run) * (1.0 + 1e-9) + 1e-12) {
            return -1;
        }
        ex.force = 1;
    }
    return 0;
}

/* lay out move m after pm with the given junction; 0 if it holds */
static int layOut(unsigned mi, sc_move *pm, int junction, double h, double hb,
        sc_geom const *q, int may_join)
{
    sc_move *m = MV(mi);
    unsigned lr = r_tail != r_head ? r_tail - 1 : SC_NONE;
    double hb_old = lr != SC_NONE ? RN(lr)->Hb : 0.0;
    double S;
    save(pm);
    if (p_tail != p_head) {
        sc_piece *last = PC(p_tail - 1);
        if (junction == J_BLEND) {
            last->L -= h;
            RN(last->run)->D -= h;
            pm->h_out = h;
        }
        S = pieceEnd(last);
    } else if (p_tail != p_hist) {
        /* after the moves done, wherever the motion has run back to */
        S = pieceEnd(PC(p_tail - 1));
    } else {
        S = ex.s;
    }
    m->h_in = junction == J_BLEND ? hb : 0.0;
    m->first = p_tail;
    if (junction == J_BLEND) {
        int k;
        if (q && q != &m->blend) {
            m->blend = *q;
        } else {
            blendGeom(pm, m, h, &m->blend);
        }
        for (k = 0; k < SC_BLEND_PARTS; k++) {
            double L = m->blend.L / SC_BLEND_PARTS;
            unsigned pi = newPiece(mi, &m->blend, k * L, L, S, &pm->in, &m->in);
            S += L;
            placePiece(pi, 0, may_join || k > 0);
        }
    }
    m->jn = junction;
    if (m->smooth) {
        /* the quintic in pieces; to the end of the line, its last half is
         * its own, else the line after it is */
        double Ls = m->sg.L;
        int whole = m->ue >= m->in.geom.L;
        double l = (whole ? 0.5 * Ls : Ls) / SC_SMOOTH_PARTS;
        int k;
        for (k = 0; k < SC_SMOOTH_PARTS; k++) {
            unsigned pi = newPiece(mi, &m->sg, k * l, l, S, &m->in, 0);
            S += l;
            placePiece(pi, k == 0 && junction == J_STOP,
                    may_join || junction == J_BLEND || k > 0);
        }
        if (whole) {
            m->own = newPiece(mi, &m->sg, 0.5 * Ls, 0.5 * Ls, S, &m->in, 0);
        } else {
            m->own = newPiece(mi, &m->in.geom, m->ue, m->in.geom.L - m->ue, S, &m->in, 0);
        }
        placePiece(m->own, 0, 1);
    } else {
        double L0 = m->in.geom.L - m->h_in;
        int n = splitParts(mi, m, L0, S), k;
        for (k = 0; k < n; k++) {
            m->own = newPiece(mi, &m->in.geom, m->h_in + k * L0 / n, L0 / n, S, &m->in, 0);
            S += L0 / n;
            placePiece(m->own, k == 0 && junction == J_STOP,
                    k > 0 || may_join || junction == J_BLEND);
        }
    }

    /* the speeds allowed at the new run starts, and at the old last one */
    unsigned r;
    unsigned from = lr != SC_NONE ? lr : r_head;
    for (r = r_tail - 1;; r--) {
        RN(r)->Hb = hbCompute(r);
        if (r == from) {
            break;
        }
    }
    if (lr != SC_NONE) {
        int force = 0;
        nlowered = 0;
        if (RN(lr)->Hb < hb_old * (1.0 - 1e-9) - 1e-12 && ex.run != lr && lowerBack(lr) != 0) {
            unlower();
            restore(pm);
            return -1;
        }
        if (ex.run == lr && junction == J_BLEND && !ex.rev) {
            /* the motion is in it: it has to make the new end */
            sc_run const *R = RN(lr);
            double vlow = scReachDown(ex.v, ex.a, R->S0 + R->D - ex.s, R->A, R->J);
            if (vlow < 0.0 || vlow > hbNext(lr) * (1.0 + 1e-9) + 1e-12) {
                unlower();
                restore(pm);
                return -1;
            }
            force = 1;
        }
        if (force) {
            ex.force = 1;
        }
        if (lr != r_head) {
            hb_from = lr - 1;
        }
    }
    return 0;
}

/* the queue from the last move's layout on, to put back */
static struct {
    unsigned p_tail, r_tail, hb_from, p0, r0;
    int np, nr;
    sc_piece pc[SC_BLEND_PARTS + SC_SMOOTH_PARTS + 2];
    sc_run rn[SC_BLEND_PARTS + SC_SMOOTH_PARTS + 2];
    sc_move mv, mv1;
} ck;

static int ckTake(unsigned p0, unsigned r0, unsigned mi)
{
    int i;
    ck.np = (int)(p_tail - p0);
    ck.nr = (int)(r_tail - r0);
    if (ck.np < 0 || ck.np > SC_BLEND_PARTS + SC_SMOOTH_PARTS + 2
            || ck.nr < 0 || ck.nr > SC_BLEND_PARTS + SC_SMOOTH_PARTS + 2) {
        return -1;
    }
    ck.p_tail = p_tail;
    ck.r_tail = r_tail;
    ck.hb_from = hb_from;
    ck.p0 = p0;
    ck.r0 = r0;
    for (i = 0; i < ck.np; i++) {
        ck.pc[i] = *PC(p0 + i);
    }
    for (i = 0; i < ck.nr; i++) {
        ck.rn[i] = *RN(r0 + i);
    }
    ck.mv = *MV(mi);
    ck.mv1 = *MV(mi - 1);
    return 0;
}

static void ckPut(unsigned mi)
{
    int i;
    p_tail = ck.p_tail;
    r_tail = ck.r_tail;
    hb_from = ck.hb_from;
    for (i = 0; i < ck.np; i++) {
        *PC(ck.p0 + i) = ck.pc[i];
    }
    for (i = 0; i < ck.nr; i++) {
        /* as they were; speeds allowed before them that the layout
         * lowered stay lowered, which is safe */
        *RN(ck.r0 + i) = ck.rn[i];
    }
    *MV(mi) = ck.mv;
    *MV(mi - 1) = ck.mv1;
}

/* the motion is far enough back to lay out the last move pmi again */
static int relayOk(unsigned pmi)
{
    if (!last_lay.valid || last_lay.mi != pmi || ex.rev || ex.rebuilding || ex.hr_busy
            || ex.mode != EX_PATH || (int)(pmi - 1 - m_head) < 0) {
        return 0;
    }
    sc_saved const *s = &last_lay.s;
    if (!s->have_piece || !s->have_run || MV(pmi - 1)->own != s->p_tail - 1) {
        return 0;
    }
    unsigned lr = s->r_tail - 1;
    if ((int)(lr - r_head) < 0 || RN(lr)->entered) {
        return 0;
    }
    if (ex.run != SC_NONE) {
        return (int)(lr - ex.run) > 0;
    }
    return ex.v == 0.0 && !ex.waiting && ex.s <= RN(lr)->S0 + 1e-9;
}

/* the tangent T (unit in XYZ) and curvature K at b of the circle through
 * a, b and c; a straight line if they are on one */
static void circleAt(sc_vec const *a, sc_vec const *b, sc_vec const *c, sc_vec *T, sc_vec *K)
{
    double u[3], w[3], uu = 0.0, ww = 0.0, uw = 0.0;
    int i;
    for (i = 0; i < 3; i++) {
        u[i] = a->v[i] - b->v[i];
        w[i] = c->v[i] - b->v[i];
        uu += u[i] * u[i];
        ww += w[i] * w[i];
        uw += u[i] * w[i];
    }
    memset(T, 0, sizeof(*T));
    memset(K, 0, sizeof(*K));
    double det = uu * ww - uw * uw;
    double lu = sqrt(uu), lw = sqrt(ww), t[3], tt = 0.0;
    for (i = 0; i < 3; i++) {
        t[i] = w[i] / lw - u[i] / lu;
        tt += t[i] * t[i];
    }
    if (det > 1e-12 * uu * ww) {
        /* the centre x from b: x.u = uu / 2, x.w = ww / 2 */
        double al = 0.5 * ww * (uu - uw) / det, be = 0.5 * uu * (ww - uw) / det;
        double x[3], xx = 0.0, xt = 0.0;
        for (i = 0; i < 3; i++) {
            x[i] = al * u[i] + be * w[i];
            xx += x[i] * x[i];
        }
        for (i = 0; i < 3; i++) {
            K->v[i] = x[i] / xx;
            xt += x[i] * t[i];
        }
        /* the tangent is across the radius */
        tt = 0.0;
        for (i = 0; i < 3; i++) {
            t[i] -= xt / xx * x[i];
            tt += t[i] * t[i];
        }
    }
    tt = sqrt(tt);
    for (i = 0; i < 3; i++) {
        T->v[i] = t[i] / tt;
    }
}

/* the largest distance in XYZ of quintic q from the line of m */
static double smoothDev(sc_move const *m, sc_geom const *q)
{
    sc_geom const *g = &m->in.geom;
    double worst = 0.0;
    int k, i;
    for (k = 1; k < SC_SMOOTH_SAMPLES; k++) {
        sc_vec p;
        double d[3], dg = 0.0, dd = 0.0;
        scGeomEval(q, q->L * k / SC_SMOOTH_SAMPLES, &p, 0, 0);
        for (i = 0; i < 3; i++) {
            d[i] = p.v[i] - g->p0.v[i];
            dg += d[i] * g->g.v[i];
        }
        for (i = 0; i < 3; i++) {
            double e = d[i] - dg * g->g.v[i];
            dd += e * e;
        }
        worst = mx(worst, dd);
    }
    return sqrt(worst);
}

/* where on line m, at u */
static void linePoint(sc_move const *m, double u, sc_vec *p)
{
    if (u >= m->in.geom.L) {
        *p = m->in.geom.p1;
    } else {
        scGeomEval(&m->in.geom, u, p, 0, 0);
    }
}

/* a line in XYZ alone that a chain may smooth */
static int chainLine(sc_move const *m)
{
    int i;
    if (m->in.geom.type != SC_LINE || !(m->in.tolerance > 0.0) || m->in.sync != TC_SYNC_NONE
            || m->in.kind != SC_MOVE_PATH) {
        return 0;
    }
    for (i = 3; i < SC_NAX; i++) {
        if (m->in.geom.g.v[i] != 0.0) {
            return 0;
        }
    }
    return 1;
}

static int chainLay(unsigned mi, sc_move *pm, int junction, double ha, double hb,
        sc_geom const *q)
{
    return layOut(mi, pm, junction, ha, hb, q, 1) == 0
        || layOut(mi, pm, junction, ha, hb, q, 0) == 0 ? 0 : -1;
}

/*
 * Whether the chain's quintics qp (pm's, to the corner) and qm (m's, from
 * it) allow at least the speed a blend of the corner would. Through the
 * corners the chain follows every turn of the lines, which is right for a
 * curve written as chords; lines that zigzag within the tolerance (to and
 * fro, or the noise of a CAM) a blend cuts across, and runs faster.
 */
static int chainPays(sc_move const *p1, sc_move const *pm, sc_move const *m,
        sc_vec const *K, sc_geom const *qp, sc_geom const *qm)
{
    sc_bounds b;
    sc_vec T0, K0;
    double kr = mn(kinsShare(&pm->in), kinsShare(&m->in));
    double F = cornerFeed(pm, m), vc, vb, tb, dot = 0.0;
    int i;
    /* to and fro: the turn at the corner before is the other way. A curve
     * through its chords turns one way, but at an inflection */
    if (!chainLine(p1) || p1 == pm) {
        return 1;
    }
    circleAt(&p1->in.geom.p0, &pm->in.geom.p0, &pm->in.geom.p1, &T0, &K0);
    for (i = 0; i < SC_NAX; i++) {
        dot += K0.v[i] * K->v[i];
    }
    if (dot >= 0.0) {
        return 1;
    }
    double hmax = mn(0.5 * pm->in.geom.L, 0.5 * m->in.geom.L);
    hmax = mn(hmax, 0.999 * PC(pm->own)->L);
    scGeomBounds(qp, 0.0, qp->L, &b);
    vc = pieceCap(&pm->in, &b, scGeomStretch(qp, 0.0, qp->L), kr);
    scGeomBounds(qm, 0.0, qm->L, &b);
    vc = mn(vc, pieceCap(&m->in, &b, scGeomStretch(qm, 0.0, qm->L), kr));
    vc = mn(vc, F);
    if (vc >= F || hmax <= 1e-6) {
        return 1;
    }
    double h = blendLength(pm, m, hmax);
    if (h <= 1e-6) {
        return 1;
    }
    vb = blendCap(pm, m, h, &tb);
    return !(vb > vc * (1.0 + 1e-6));
}

/*
 * Chains of short lines, as CAM writes a curve. A blend of its own at each
 * corner turns from straight to curved and back within a line, and the
 * jerk that takes grows with the cube of the speed. In a chain each line
 * runs instead a quintic from corner to corner, through the corners: there
 * its tangent and curvature are those of the circle through the corner and
 * the two next to it, so along the chain the curvature changes as little
 * as the curve the corners were taken from. A line added is smoothed to
 * end in its own direction with no curvature, at its end or, if that is
 * outside the tolerance, at its middle and straight on from there; when
 * the next line continues the chain, it is laid out again to run the curve
 * to its end as the next one starts. Within the tolerance of both lines only, else the corner is
 * blended as any other. 0 if m is laid out, else the queue is as it was.
 */
static int chainTry(unsigned mi, sc_move *pm, sc_move *m)
{
    static sc_geom qp, qm;
    static sc_vec T, K, zero;
    unsigned pmi = mi - 1;
    sc_move *p1 = MV(pmi - 1);
    if (!chainLine(pm) || !chainLine(m) || pm->h_out != 0.0
            || tangentAngle(&pm->in.geom, &m->in.geom) > SC_CHAIN_ANGLE
            || pm->in.geom.L > SC_CHAIN_RATIO * m->in.geom.L
            || m->in.geom.L > SC_CHAIN_RATIO * pm->in.geom.L
            || !relayOk(pmi)) {
        return -1;
    }
    circleAt(&pm->in.geom.p0, &pm->in.geom.p1, &m->in.geom.p1, &T, &K);
    double us = pm->smooth ? pm->us : pm->h_in;
    sc_vec const *T0 = pm->smooth ? &pm->T0 : &pm->in.geom.g;
    sc_vec const *K0 = pm->smooth ? &pm->K0 : &zero;
    if (pm->in.geom.L - us < 1e-6) {
        return -1;
    }
    /* through the corner if that keeps within the tolerance; else inside
     * it by half the rise of the circle over the longer line, which puts
     * it as far from the lines at the corners as between them (lines a
     * CAM or canon joined have their corners on the curve, which rises
     * up to the tolerance between them) */
    sc_vec P, P0, Pm;
    double ue = 0.0;
    double k = sqrt(K.v[0] * K.v[0] + K.v[1] * K.v[1] + K.v[2] * K.v[2]);
    double Lmax = mx(pm->in.geom.L, m->in.geom.L);
    double tol = SC_TOL_SHARE * mn(pm->in.tolerance, m->in.tolerance);
    int i, inside;
    if (pm->smooth) {
        P0 = pm->P0;
    } else {
        linePoint(pm, us, &P0);
    }
    for (inside = 0; inside < 4; inside++) {
        /* m, until the line after it is known, ends in its own direction
         * with no curvature: at its end, or else at its middle and runs
         * straight on from there */
        /* once inside, the chain keeps inside while it can: a curve that
         * goes in and out at every other corner bends to and fro */
        int in = (inside >> 1) ^ (pm->smooth && pm->inside);
        double rise = in ? 0.5 * k * Lmax * Lmax / 8.0 : 0.0;
        ue = inside & 1 ? 0.5 * m->in.geom.L : m->in.geom.L;
        if (in && (!(k > 0.0) || rise > tol)) {
            return -1;
        }
        for (i = 0; i < SC_NAX; i++) {
            P.v[i] = pm->in.geom.p1.v[i] + (in ? rise * K.v[i] / k : 0.0);
        }
        linePoint(m, ue, &Pm);
        scGeomQuintic(&qp, pm->in.geom.L - us, &P0, T0, K0, &P, &T, &K);
        scGeomQuintic(&qm, ue, &P, &T, &K, &Pm, &m->in.geom.g, &zero);
        if (smoothDev(pm, &qp) <= SC_TOL_SHARE * pm->in.tolerance
                && smoothDev(m, &qm) <= SC_TOL_SHARE * m->in.tolerance) {
            break;
        }
    }
    if (inside == 4) {
        return -1;
    }
    if (!chainPays(p1, pm, m, &K, &qp, &qm)) {
        return -1;
    }
    sc_saved const *s = &last_lay.s;
    if (ckTake(s->p_tail - 1, s->r_tail - 1, pmi) != 0) {
        return -1;
    }
    /* take pm out again and lay it out smoothed to the new end */
    double ha1 = p1->h_out, hb1 = pm->h_in;
    double hb_now = RN(s->r_tail - 1)->Hb;
    int jn = pm->jn;
    p_tail = s->p_tail;
    r_tail = s->r_tail;
    *RN(r_tail - 1) = s->run;
    RN(r_tail - 1)->Hb = hb_now;
    *PC(p1->own) = s->piece;
    p1->h_out = s->h_out;
    if (!pm->smooth) {
        pm->smooth = 1;
        pm->us = us;
        pm->T0 = *T0;
        pm->K0 = *K0;
        pm->P0 = P0;
    }
    pm->ue = pm->in.geom.L;
    pm->P1 = P;
    pm->T1 = T;
    pm->K1 = K;
    pm->sg = qp;
    if (chainLay(pmi, p1, jn, ha1, hb1, jn == J_BLEND ? &pm->blend : 0) != 0) {
        ckPut(pmi);
        return -1;
    }
    m->smooth = 1;
    m->us = 0.0;
    m->ue = ue;
    m->inside = (inside >> 1) ^ (pm->smooth && pm->inside);
    m->P0 = P;
    m->P1 = Pm;
    m->T0 = T;
    m->K0 = K;
    m->T1 = m->in.geom.g;
    m->K1 = zero;
    m->sg = qm;
    if (chainLay(mi, pm, J_CHAIN, 0.0, 0.0, 0) != 0) {
        m->smooth = 0;
        ckPut(pmi);
        return -1;
    }
    return 0;
}
/* forget the oldest moves done while the ring needs the room */
static void histTrim(void)
{
    while ((int)(m_tail - m_hist) >= SC_MOVES - 1 && (int)(m_hist - m_head) < 0) {
        m_hist++;
        while ((int)(p_hist - p_head) < 0 && (int)(PC(p_hist)->move - m_hist) < 0) {
            p_hist++;
        }
        while ((int)(r_hist - r_head) < 0 && (int)(RN(r_hist)->p1 - p_hist) < 0) {
            r_hist++;
        }
    }
}

int scAddMove(sc_move_in const *in)
{
    if (scQueueFull()) {
        return -1;
    }
    if (!ex.rev) {
        histTrim();
    }
    unsigned mi = m_tail;
    sc_move *m = MV(mi);
    memset(m, 0, sizeof(*m));
    m->in = *in;
    sc_move *pm = m_tail != m_head ? MV(m_tail - 1) : 0;
    int junction = J_STOP, chained = 0;
    double h = 0.0;
    if (pm) {
        int tc = pm->in.term_cond;
        double ang = tangentAngle(&pm->in.geom, &m->in.geom);
        int lines = pm->in.geom.type == SC_LINE && m->in.geom.type == SC_LINE;
        int gated = pm->in.indexer_jnum != -1 || m->in.indexer_jnum != -1 || m->in.atspeed
            || pm->in.sync != m->in.sync || pm->in.uu_per_rev != m->in.uu_per_rev
            || pm->in.kind != SC_MOVE_PATH || m->in.kind != SC_MOVE_PATH
            /* a rapid and a feed move are not blended, nor joined: the
             * feed starts at rest where it is programmed (stock tp alike) */
            || (pm->in.canon_type == EMC_MOTION_TYPE_TRAVERSE)
                != (m->in.canon_type == EMC_MOTION_TYPE_TRAVERSE);
        if (!gated && lines && ang < 1e-9
                && (tc == TC_TERM_COND_PARABOLIC || tc == TC_TERM_COND_TANGENT
                    || tc == TC_TERM_COND_EXACT)) {
            junction = J_STRAIGHT;
        } else if (!gated && (tc == TC_TERM_COND_PARABOLIC || tc == TC_TERM_COND_TANGENT)
                && lines && chainTry(mi, pm, m) == 0) {
            chained = 1;
        } else if (!gated && (tc == TC_TERM_COND_PARABOLIC || tc == TC_TERM_COND_TANGENT)) {
            sc_piece const *op = PC(pm->own);
            double hmax = mn(0.5 * pm->in.geom.L, 0.5 * m->in.geom.L);
            hmax = mn(hmax, 0.999 * op->L);
            /* no more than a quarter turn of an arc or helix: a blend leg
             * over more is far outside any tolerance, and the deviation
             * check over it costs a search per turn */
            hmax = mn(hmax, quarterTurn(&pm->in.geom));
            hmax = mn(hmax, quarterTurn(&m->in.geom));
            /* the blend starts past the motion, with room for it to stop
             * before it when it is moving forwards; also when it stands
             * in the move or runs back over it */
            double stop = 0.0;
            if (ex.run != SC_NONE && !ex.rev) {
                sc_run const *R = RN(ex.run);
                stop = scRamp(ex.v, ex.a, 0.0, R->A, R->J, 0);
            }
            hmax = mn(hmax, pieceEnd(op) - ex.s - stop - 1e-6);
            h = blendLength(pm, m, hmax);
            if (h > 1e-6 && blendPays(pm, m, h)) {
                junction = J_BLEND;
            }
        }
    }
    /* try the layout asked for, then ones that change less of the queue */
    if (chained) {
        /* laid out */
    } else if (layOut(mi, pm, junction, h, h, 0, 1) != 0
            && layOut(mi, pm, junction, h, h, 0, 0) != 0) {
        int k, ok = 0;
        for (k = 0; k < 4 && junction == J_BLEND && !ok; k++) {
            h *= 0.5;
            ok = h > 1e-6 && layOut(mi, pm, J_BLEND, h, h, 0, 0) == 0;
        }
        if (!ok && layOut(mi, pm, J_STOP, 0.0, 0.0, 0, 0) != 0) {
            sc_print("scurve: could not queue move %d\n", in->id);
            last_lay.valid = 0;
            return -1;
        }
    }
    last_lay.valid = 1;
    last_lay.mi = mi;
    last_lay.s = sv;
    m_tail++;
    if (in->kind == SC_MOVE_JOINT) {
        njoint_moves++;
    }
    /* a rigid tap comes back to where it started */
    scPoseFromVec(&goal, in->kind == SC_MOVE_TAP ? &in->geom.p0 : &in->geom.p1);
    return 0;
}

/* ------------------------------------------------------------ planning */

static double softCap(sc_run const *R, sc_cycle_in const *in)
{
    /* a pause waits for the end of a position synchronized move */
    if ((in->pausing && R->sync != TC_SYNC_POSITION) || in->aborting) {
        return 0.0;
    }
    double f;
    if (R->sync == TC_SYNC_POSITION) {
        f = fabs(ex.vrev * R->upr);
    } else if (R->sync == TC_SYNC_VELOCITY) {
        f = fabs(in->spindle_speed) * R->upr * in->feed_scale;
    } else {
        f = R->F * in->feed_scale;
    }
    if (R->vls > 0.0 && R->sync != TC_SYNC_POSITION) {
        /* the max velocity slider; at 0 the motion stands, as with stock
         * tp. A thread follows the spindle whatever it says */
        f = mn(f, mx(in->vlimit, 0.0) * R->vls);
    }
    return mn(mx(f / R->stretch, 0.0), R->V);
}

/* the speed to aim for at the end of run r: the speed allowed there, and
 * the requested feed of the runs ahead in the window */
static double endTarget(unsigned r, sc_cycle_in const *in)
{
    unsigned last = r_tail - 1;
    if (r == last) {
        return 0.0;
    }
    unsigned w = r + SC_WINDOW < last ? r + SC_WINDOW : last;
    double S = w == last ? 0.0 : RN(w + 1)->Hb;
    unsigned j;
    for (j = w; j > r; j--) {
        sc_run const *R = RN(j);
        double cap = R->stop_in ? 0.0 : mn(R->Hb, mn(softCap(R, in), softCap(RN(j - 1), in)));
        S = mn(cap, scReachUp(S, R->D, R->A, R->J));
    }
    return mn(S, RN(r + 1)->Hb);
}

/* whether run r may be run backwards: kept whole, and of path moves
 * without a spindle or an indexer, which running backwards leaves alone */
static int revOk(unsigned r)
{
    if ((int)(r - r_hist) < 0 || (int)(r - r_tail) >= 0) {
        return 0;
    }
    sc_run const *R = RN(r);
    if ((int)(R->p0 - p_hist) < 0 || R->sync != TC_SYNC_NONE) {
        return 0;
    }
    sc_move const *m = MV(PC(R->p0)->move);
    sc_move const *m1 = MV(PC(R->p1)->move);
    return m->in.kind == SC_MOVE_PATH && m->in.indexer_jnum == -1
        && m1->in.kind == SC_MOVE_PATH && m1->in.indexer_jnum == -1;
}

/* the motion can run back over the knot at the start of run r into r - 1 */
static int revOn(unsigned r)
{
    return r != r_hist && !RN(r)->stop_in && revOk(r - 1);
}

/* the speed allowed at the start of run r running backwards, from the
 * oldest run kept on: the motion has to be able to stop where it cannot go
 * on back, at a stop, where the moves kept end, or before a move it cannot
 * run backwards */
static double hrCompute(unsigned r)
{
    if (!revOn(r)) {
        return 0.0;
    }
    sc_run const *R = RN(r), *Rp = RN(r - 1);
    return mn(mn(R->V, Rp->V), scReachUp(Rp->Hr, Rp->D, Rp->A, Rp->J));
}

static void hrWork(int budget)
{
    while (ex.hr_busy && budget-- > 0) {
        RN(ex.hr_r)->Hr = hrCompute(ex.hr_r);
        if (ex.hr_r == ex.hr_end) {
            ex.hr_busy = 0;
            break;
        }
        ex.hr_r++;
    }
}

/* the speed to plan for at the start of run r running backwards, with the
 * override and the runs up to a window back (endTarget backwards) */
static double revEndTarget(unsigned r, sc_cycle_in const *in)
{
    if (!revOn(r)) {
        return 0.0;
    }
    unsigned w = (int)(r - r_hist) > SC_WINDOW ? r - SC_WINDOW : r_hist;
    double S = RN(w)->Hr;
    unsigned j;
    for (j = w + 1; (int)(j - r) <= 0; j++) {
        sc_run const *R = RN(j), *Rp = RN(j - 1);
        double cap = mn(R->Hr, mn(softCap(R, in), softCap(Rp, in)));
        S = mn(cap, scReachUp(S, Rp->D, Rp->A, Rp->J));
    }
    return S;
}

/* single block: where the move at s in run r ends, where the motion
 * stops, as stock tp does; a move just stopped at the end of is behind it */
static double stepStop(sc_run const *R, double s)
{
    unsigned i = R->p0;
    while (i != R->p1 && pieceEnd(PC(i)) <= s + 1e-9) {
        i++;
    }
    sc_move const *m = MV(PC(i)->move);
    return mn(pieceEnd(PC(m->own)), runEnd(R));
}

/* plan the rest of run r from (v, a) at s: to its end, or running
 * backwards to its start */
static int planFrom(unsigned r, double s, double v, double a, sc_cycle_in const *in, sc_prof *p,
        double *cap_out)
{
    sc_run const *R = RN(r);
    double D = ex.rev ? mx(0.0, s - R->S0) : mx(0.0, runEnd(R) - s);
    double cap = softCap(R, in);
    /* the speed allowed at the end it goes to */
    double hbn = ex.rev ? R->Hr : hbNext(r);
    *cap_out = cap;
    if (cap <= 0.0) {
        double vlow = scReachDown(v, a, D, R->A, R->J);
        if (vlow < 0.0 || vlow > hbn * (1.0 + 1e-6) + 1e-9) {
            /* it cannot stop sooner than the profile it has, which ends
             * within what the run after allows: keep that one */
            return -1;
        }
        if (vlow <= 0.0) {
            scPlanHalt(v, a, R->A, R->J, p);
            return 0;
        }
        return scPlanRun(v, a, vlow, D, vlow, R->A, R->J, p);
    }
    double vt = ex.rev ? revEndTarget(r, in) : endTarget(r, in);
    double vtop = mn(cap, R->V);
    if (in->stepping && !ex.rev && R->sync != TC_SYNC_POSITION) {
        double ds = stepStop(R, s) - s;
        if (ds > 1e-9 && scPlanRun(v, a, 0.0, ds, vtop, R->A, R->J, p) == 0) {
            return 0;
        }
        /* at the end of the move already, or it cannot stop there: the
         * run as it is */
    }
    /* no higher than it can speed up to */
    double vhigh = scReachHigh(v, a, D, R->A, R->J);
    if (vhigh >= 0.0 && vt > vhigh) {
        vt = vhigh * (1.0 - 1e-12);
    }
    if (scPlanRun(v, a, vt, D, vtop, R->A, R->J, p) == 0) {
        return 0;
    }
    {
        /* a plan made again from where a cycle left it can find that the
         * ramp it was on ends a few 1e-9 past the run: end there, which
         * keeps the motion smooth, rather than take it for a run it
         * cannot make */
        double dr = scRamp(v, a, vt, R->A, R->J, 0);
        if (dr > D && dr <= D + SC_OVER_END * (1.0 + D)
                && scPlanRun(v, a, vt, dr, vtop, R->A, R->J, p) == 0) {
            return 0;
        }
    }
    /* it cannot slow down to the feed asked for in time: as low as it can */
    double vlow = scReachDown(v, a, D, R->A, R->J);
    if (vlow < 0.0) {
#ifdef SC_DEBUG
        sc_print("planFrom fail0: v %.9f a %.9f D %.9f\n", v, a, D);
#endif
        return -1;
    }
    /* above the speed allowed at its end only by rounding, which the
     * runs after take up the same way; anything more is a planner bug */
    double v1 = mx(vt, vlow * (1.0 + 1e-9) + 1e-12);
    if (v1 > hbn * (1.0 + 1e-6) + 1e-9) {
        sc_print("scurve: run at %f ends at %f, over the %f allowed\n", R->S0, v1, hbn);
    }
    if (scPlanRun(v, a, v1, D, mx(vtop, v1), R->A, R->J, p) == 0) {
        return 0;
    }
    /* under a jerk limit the speeds it can end at need not be one span:
     * it may stop in time and yet not slow to just v1. The highest it
     * can end at below that, then */
    if (vlow <= 0.0 && scPlanRun(v, a, 0.0, D, vtop, R->A, R->J, p) == 0) {
        double lo = 0.0, hi = v1;
        int k;
        for (k = 0; k < 40 && hi - lo > 1e-9 * (1.0 + hi); k++) {
            double mid = 0.5 * (lo + hi);
            if (scPlanRun(v, a, mid, D, vtop, R->A, R->J, p) == 0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return scPlanRun(v, a, lo, D, vtop, R->A, R->J, p);
    }
    return -1;
}

static int replan(sc_cycle_in const *in)
{
    sc_prof p;
    double cap;
    if (planFrom(ex.run, ex.s, ex.v, ex.a, in, &p, &cap) != 0) {
        return -1;
    }
    ex.prof = p;
    ex.prof_s0 = ex.s;
    ex.prof_t = 0.0;
    ex.cap_planned = cap;
    ex.step_planned = in->stepping;
    ex.hb_planned = ex.rev ? revEndTarget(ex.run, in) : hbNext(ex.run);
    ex.end_bound = (ex.rev ? !revOn(ex.run) : ex.run + 1 == r_tail)
        || p.v1 >= ex.hb_planned * (1.0 - 1e-6);
    ex.force = 0;
    return 0;
}

static int gatesOpen(unsigned r, sc_cycle_in const *in)
{
    sc_run const *R = RN(r);
    sc_move const *m = MV(PC(R->p0)->move);
    if (!R->stop_in && ex.v > 0.0) {
        return 1;
    }
    if ((int)(R->p0 - p_head) > 0) {
        /* a locking indexer locks again before anything else moves */
        sc_move const *pm = MV(PC(R->p0 - 1)->move);
        if (pm != m && pm->in.indexer_jnum != -1 && in->set_unlock) {
            in->set_unlock(pm->in.indexer_jnum, 0);
            if (in->is_unlocked && in->is_unlocked(pm->in.indexer_jnum)) {
                return 0;
            }
        }
    }
    ex.atspeed_wait = 0;
    if (m->in.atspeed && !in->spindles_at_speed) {
        ex.atspeed_wait = 1 + m->in.id;
        return 0;
    }
    if (m->in.indexer_jnum != -1 && in->set_unlock) {
        in->set_unlock(m->in.indexer_jnum, 1);
        if (in->is_unlocked && !in->is_unlocked(m->in.indexer_jnum)) {
            return 0;
        }
    }
    return 1;
}

/* stop as fast as the limits allow, the last resort when no profile fits
 * what is left of the run: the stop may run on into the runs after */
static void haltHere(sc_run const *R)
{
    sc_print("scurve: no plan at %f, v %f a %f: stopping\n", ex.s, ex.v, ex.a);
    scPlanHalt(ex.v, ex.a, R->A, R->J, &ex.prof);
    ex.prof_s0 = ex.s;
    ex.prof_t = 0.0;
    ex.force = 0;
}

/* ------------------------------------------------------------ spindle sync */

/* the spindle speed now from the position changes over the past span
 * (as many as are kept), and its acceleration from the span before: the
 * mean is that of half a span ago */
static double spindleSpeed(double span_t, double dt, double *acc)
{
    int n = (int)(span_t / dt + 0.5), k;
    if (n < 1) {
        n = 1;
    }
    if (n > SC_RHIST / 2) {
        n = SC_RHIST / 2;
    }
    if (n > ex.rd_n) {
        n = ex.rd_n;
    }
    double sum = 0.0, sum0 = 0.0;
    for (k = 1; k <= n; k++) {
        sum += ex.rdel[(ex.rd_i + SC_RHIST - k) % SC_RHIST];
    }
    double span = n * dt, v = sum / span;
    *acc = 0.0;
    if (ex.rd_n >= 2 * n) {
        for (k = n + 1; k <= 2 * n; k++) {
            sum0 += ex.rdel[(ex.rd_i + SC_RHIST - k) % SC_RHIST];
        }
        *acc = (sum - sum0) / (span * span);
        v += 0.5 * *acc * span;
    }
    return v;
}

/* read the spindle, while a position synchronized move waits for it or
 * follows it */
static void spindleRead(sc_cycle_in const *in)
{
    if (!(ex.synced || ex.index_wait) || !in->spindle_revs) {
        return;
    }
    double r = in->spindle_revs(ex.spindle);
    int jump = 0;
    if (ex.have_revs && !ex.rev_skipped) {
        double d = r - ex.revs;
        if (ex.rd_n > 0 && fabs(d - ex.rdel[(ex.rd_i + SC_RHIST - 1) % SC_RHIST]) > 0.25) {
            /* the count reset at the index; no spindle changes speed by a
             * quarter of a revolution per cycle. That is the index the
             * move waits for, a cycle before motion clears the request */
            jump = 1;
        }
        if (ex.index_wait && !ex.index_seen && in->index_pending
                && !in->index_pending(ex.spindle)) {
            /* the index came since the last read: the count may have reset
             * in between, with no speeds read before to tell */
            jump = 1;
        }
        if (jump && ex.index_wait) {
            ex.index_seen = 1;
            if (ex.rd_n == 1) {
                /* the one read kept since the request had nothing before it
                 * to be checked against: the reset itself, when motion
                 * clears the request a cycle after the count reset */
                ex.rd_n = ex.rd_i = 0;
            }
        }
    }
    /* one read in a row at most is left out: a change that lasts is real */
    ex.rev_skipped = jump;
    if (ex.have_revs && !jump) {
        double d = r - ex.revs;
        ex.rdel[ex.rd_i] = d;
        ex.rd_i = (ex.rd_i + 1) % SC_RHIST;
        if (ex.rd_n < SC_RHIST) {
            ex.rd_n++;
        }
        ex.vrev = spindleSpeed(SC_RSPAN, in->dt, &ex.arev);
        ex.vrev_steady = spindleSpeed(SC_RSPAN_STEADY, in->dt, &ex.arev_steady);
    }
    ex.revs_prev = ex.have_revs ? ex.revs : r;
    ex.revs = r;
    ex.have_revs = 1;
}

/* where the spindle puts the motion along the path */
static double syncTarget(void)
{
    return ex.sync_s0 + (ex.revs - ex.sync_r0) * ex.sync_upr;
}

static double syncTol(void)
{
    return SC_SYNC_TOL * fabs(ex.sync_upr) + 1e-12;
}

/* whether position synchronized run r may start: the spindle at speed and
 * its index seen, unless the motion follows it already */
static int syncReady(sc_run const *R, sc_move const *m, sc_cycle_in const *in)
{
    if (ex.synced && ex.spindle == m->in.spindle) {
        if (m->in.uu_per_rev != ex.sync_upr) {
            /* another pitch from here on, in step with the one before */
            ex.sync_r0 += (R->S0 - ex.sync_s0) / ex.sync_upr;
            ex.sync_s0 = R->S0;
            ex.sync_upr = m->in.uu_per_rev;
        }
        return 1;
    }
    if (!in->spindles_at_speed) {
        ex.atspeed_wait = 1 + m->in.id;
        return 0;
    }
    ex.atspeed_wait = 0;
    if (!ex.index_wait) {
        ex.spindle = m->in.spindle;
        ex.synced = 0;
        ex.have_revs = 0;
        ex.rev_skipped = 0;
        ex.rd_n = ex.rd_i = 0;
        ex.vrev = ex.vrev_steady = ex.arev = ex.arev_steady = 0.0;
        ex.index_wait = 1;
        ex.index_id = m->in.id;
        ex.index_seen = 0;
        if (in->request_index) {
            in->request_index(ex.spindle);
        }
        spindleRead(in);
        return 0;
    }
    if (!ex.index_seen && in->index_pending && in->index_pending(ex.spindle)) {
        return 0;
    }
    /* the count is zero at the index: the move starts angle_offset past it */
    ex.index_wait = 0;
    ex.synced = 1;
    ex.sync_s0 = R->S0;
    ex.sync_r0 = m->in.angle_offset;
    ex.sync_upr = m->in.uu_per_rev;
    ex.over_t = 0.0;
    ex.over_done = 0;
    return 1;
}

static void profAdvance(double t)
{
    double ds;
    ex.prof_t += t;
    scProfEval(&ex.prof, ex.prof_t, &ds, &ex.v, &ex.a, &ex.j);
    ex.s = ex.prof_s0 + ds;
}

/* plan to join the spindle target tgt moving at vt */
static void trackPlan(sc_run const *R, double tgt, double vt, double at, double vmin)
{
    double A = R->A, J = R->J;
    /* near the speed bound the motion leaves the target's acceleration
     * to the target and ramps its own out */
    double ap = ex.bound ? 0.0 : at;
    scPlanTrack(ex.v, ex.a, tgt - ex.s, vt, ap, vmin, R->V, A, J, &ex.prof);
    /* a plan whose changes of speed reach on into the next synchronized
     * runs, a blend into a taper or a curve, keeps to their limits too:
     * with the line's jerk it took a blend 3 % over the axis jerk */
    unsigned r = ex.run;
    double s_end = ex.s + mx(0.0, ex.prof.D);
    int lower = 0;
    while (r + 1 != r_tail && s_end > runEnd(RN(r))) {
        r++;
        if (RN(r)->sync != TC_SYNC_POSITION) {
            break;
        }
        if (RN(r)->A < A || RN(r)->J < J) {
            A = mn(A, RN(r)->A);
            J = mn(J, RN(r)->J);
            lower = 1;
        }
    }
    /* not where the motion's acceleration is more than the lower limits
     * could ramp out short of the speed bound: that took it past the
     * bound, which the run's own limits keep it to */
    if (lower && fabs(ex.a) <= A && fabs(ex.v) + 0.5 * ex.a * ex.a / J <= R->V) {
        scPlanTrack(ex.v, ex.a, tgt - ex.s, vt, ap, vmin, R->V, A, J, &ex.prof);
    }
    ex.prof_s0 = ex.s;
    ex.prof_t = 0.0;
    ex.trk_tgt0 = tgt;
    ex.trk_vt = vt;
    ex.trk_at = at;
    ex.force = 0;
}

/* whether the spindle has left the course the tracking was planned for:
 * off it by the tolerance, or changing its acceleration, which would take
 * it off before long */
static int trackOff(sc_run const *R, double tgt, double at, double t)
{
    double tp = ex.prof_t;
    /* past its end the plan goes on with the target's acceleration: plan
     * again before that takes the motion so near the speed bound that
     * the acceleration could not be ramped out short of it */
    int bound = 0;
    if (ex.prof.a1 != 0.0 && tp + 2.0 * t >= ex.prof.T) {
        double ds, v2, a2;
        scProfEval(&ex.prof, tp + 2.0 * t, &ds, &v2, &a2, 0);
        bound = a2 * v2 > 0.0 && fabs(v2) + 0.5 * a2 * a2 / R->J >= R->V;
    }
    ex.bound = bound;
    /* a plan that left out the target's acceleration (scPlanTrack, to
     * keep within the speed bounds) has the motion fall behind once done */
    /* nor does a plan that a speed bound kept from the target: done and
     * still off it, it plans again, under the bound of the run the motion
     * is in by then */
    return ex.force
        || fabs(tgt - (ex.trk_tgt0 + tp * (ex.trk_vt + 0.5 * ex.trk_at * tp))) > syncTol()
        || fabs(at - ex.trk_at) > SC_SYNC_ATOL * R->A
        || (tp >= ex.prof.T && ex.prof.a1 != ex.trk_at)
        || (tp >= ex.prof.T && fabs(tgt - ex.s) > 2.0 * syncTol())
        || bound;
}

/* whether the tracking would, two cycles on, leave the motion unable to
 * slow down for what lies ahead: the end of the synchronized moves, or a
 * lower speed allowed at a run ahead */
static int trackMustLeave(double t)
{
    double ds, v2, a2;
    scProfEval(&ex.prof, ex.prof_t + 2.0 * t, &ds, &v2, &a2, 0);
    double s2 = ex.prof_s0 + ds;
    unsigned r = ex.run;
    while (r + 1 != r_tail && s2 > runEnd(RN(r))) {
        r++;
        if (RN(r)->sync != TC_SYNC_POSITION || RN(r)->stop_in) {
            return 1;
        }
    }
    sc_run const *R = RN(r);
    double vlow = scReachDown(v2, a2, runEnd(R) - s2, R->A, R->J);
    return vlow < 0.0 || vlow > hbNext(r) * (1.0 + 1e-9) + 1e-12;
}

static void overrunCheck(sc_run const *R, double vt, double t, sc_cycle_out *out)
{
    if (fabs(vt) > R->V * 1.01 + 1e-9) {
        ex.over_t += t;
        if (ex.over_t >= SC_OVERRUN_TIME && !ex.over_done) {
            out->sync_overrun = ex.spindle + 1;
            out->sync_overrun_by = fabs(vt) - R->V;
            ex.over_done = 1;
        }
    } else {
        /* run down rather than reset: a coarse encoder at a low speed
         * gives a speed that dips under the bound now and then */
        ex.over_t = mx(0.0, ex.over_t - t);
    }
}

/* t of following the spindle along a position synchronized run; 0 when
 * the motion has to slow down for what lies ahead, which the run's own
 * profile does from here */
static int trackCycle(sc_cycle_in const *in, double t, sc_cycle_out *out)
{
    sc_run const *R = RN(ex.run);
    if (in->aborting) {
        return 0;
    }
    /* the speed over the longer span while the spindle is steady, and
     * over the short one while it changes speed, which the longer one
     * would follow late */
    double tgt = syncTarget(), vt = ex.vrev_steady * ex.sync_upr;
    if (fabs(ex.arev_steady * ex.sync_upr) > SC_SYNC_ATOL * R->A
            || fabs(ex.vrev - ex.vrev_steady) * fabs(ex.sync_upr) > SC_SYNC_ATOL * R->A * SC_RSPAN_STEADY) {
        vt = ex.vrev * ex.sync_upr;
    }
    if (trackOff(R, tgt, 0.0, t)) {
        /* a synchronized feed is a steady spindle: its acceleration is
         * left out, which keeps the motion from turning back */
        trackPlan(R, tgt, vt, 0.0, 0.0);
    }
    if (trackMustLeave(t)) {
        return 0;
    }
    profAdvance(t);
    while (ex.s > runEnd(RN(ex.run)) && ex.run + 1 != r_tail) {
        ex.run++;
        RN(ex.run)->entered = 1;
        /* the plan was made under the limits of the run before: past a
         * blend that slowed the motion, this one may catch up faster */
        if (RN(ex.run)->V != R->V || RN(ex.run)->A != R->A || RN(ex.run)->J != R->J) {
            ex.force = 1;
        }
    }
    overrunCheck(RN(ex.run), vt, t, out);
    return 1;
}

static void enterNext(sc_cycle_in const *in);

/* t of a rigid tap: in following the spindle, reversing it at the bottom,
 * out following it to the start, reversing it again, and back to the
 * start, where the spindle reversal took the motion past it */
static int tapCycle(sc_cycle_in const *in, double t, sc_cycle_out *out)
{
    sc_run const *R = RN(ex.run);
    sc_move const *m = MV(PC(R->p0)->move);
    double L = m->in.geom.L, x = ex.s - R->S0;
    double over = SC_TAP_OVER * fabs(ex.sync_upr);
    if (in->aborting && ex.tap_state != TAP_HALT) {
        ex.tap_state = TAP_HALT;
        scPlanHalt(ex.v, ex.a, R->A, R->J, &ex.prof);
        ex.prof_s0 = ex.s;
        ex.prof_t = 0.0;
    }
    switch (ex.tap_state) {
    case TAP_IN:
        if (x >= L) {
            if (in->scale_spindle) {
                in->scale_spindle(ex.spindle, -m->in.tap_scale);
            }
            ex.tap_state = TAP_REVERSING;
        }
        break;
    case TAP_REVERSING:
        if (ex.revs < ex.revs_prev) {
            ex.tap_state = TAP_OUT;
        }
        break;
    case TAP_OUT:
        if (x <= 0.0) {
            if (in->scale_spindle) {
                in->scale_spindle(ex.spindle, -1.0 / m->in.tap_scale);
            }
            ex.tap_state = TAP_FINAL_REVERSAL;
        }
        break;
    case TAP_FINAL_REVERSAL:
        if (ex.revs > ex.revs_prev) {
            ex.tap_state = TAP_PLACE;
            ex.force = 1;
        }
        break;
    }
    if (ex.tap_state != TAP_HALT) {
        double tgt, vt, at;
        if (ex.tap_state == TAP_PLACE) {
            tgt = R->S0;
            vt = at = 0.0;
        } else {
            tgt = syncTarget();
            vt = ex.vrev * ex.sync_upr;
            at = ex.arev * ex.sync_upr;
            if (ex.tap_state == TAP_IN) {
                /* a spindle the axis cannot keep up with on the way in is
                 * reported, as for a thread: the tap would break */
                overrunCheck(R, vt, t, out);
            }
            if (tgt > R->S0 + L + over) {
                tgt = R->S0 + L + over;
                vt = at = 0.0;
            } else if (tgt < R->S0 - over) {
                tgt = R->S0 - over;
                vt = at = 0.0;
            }
        }
        if (trackOff(R, tgt, at, t)) {
            trackPlan(R, tgt, vt, at, -R->V);
        }
    }
    profAdvance(t);
    if (ex.prof_t >= ex.prof.T) {
        if (ex.tap_state == TAP_HALT) {
            ex.v = ex.a = ex.j = 0.0;
        } else if (ex.tap_state == TAP_PLACE && fabs(ex.s - R->S0) < 1e-6) {
            /* back at the start: the tap is done, and the motion no longer
             * where the spindle would put it: a synchronized move after
             * it waits for the index again */
            ex.s = runEnd(R);
            ex.v = ex.a = ex.j = 0.0;
            ex.synced = 0;
            ex.mode = EX_PATH;
            enterNext(in);
        }
    }
    return 1;
}

/* start run r from the motion's state at its start */
static int enterRun(unsigned r, sc_cycle_in const *in)
{
    sc_run *R = RN(r);
    sc_move const *m = MV(PC(R->p0)->move);
    if (!gatesOpen(r, in) || (R->sync == TC_SYNC_POSITION && !syncReady(R, m, in))) {
        ex.waiting = 1;
        return -1;
    }
    ex.waiting = 0;
    ex.atspeed_wait = 0;
    R->entered = 1;
    ex.run = r;
    ex.rhint = r;
    /* the motion goes on from where it is: at the start of the run, or
     * past it when a halt overran the run before */
    ex.s = mx(ex.s, R->S0);
    if (R->sync != TC_SYNC_POSITION) {
        /* a feed per revolution follows the spindle by speed only: a
         * thread after it waits for the index again */
        ex.synced = 0;
    }
    if (m->in.kind == SC_MOVE_TAP) {
        ex.mode = EX_TAP;
        ex.tap_state = TAP_IN;
        ex.force = 1;
        return 0;
    }
    if (R->sync == TC_SYNC_POSITION && !in->aborting) {
        ex.mode = EX_TRACK;
        ex.force = 1;
        return 0;
    }
    ex.mode = EX_PATH;
    if (replan(in) != 0) {
        haltHere(R);
    }
    return 0;
}

/* at rest at the end of run ex.run: on to the next, if it may start */
static void enterNext(sc_cycle_in const *in)
{
    if (ex.run + 1 == r_tail || enterRun(ex.run + 1, in) != 0) {
        ex.run = SC_NONE;
        ex.v = ex.a = ex.j = 0.0;
    }
}

/* t of a tracking or tap mode; 0 when the run's profile, planned here,
 * takes over */
static int modeStep(sc_cycle_in const *in, double t, sc_cycle_out *out)
{
    if (ex.mode == EX_TAP) {
        return tapCycle(in, t, out);
    }
    if (trackCycle(in, t, out)) {
        return 1;
    }
    ex.mode = EX_PATH;
    if (replan(in) != 0) {
        haltHere(RN(ex.run));
    }
    return 0;
}

/* ------------------------------------------------------------ cycle */

static void dropDone(sc_cycle_in const *in)
{
    while (r_head != r_tail && r_head != ex.run && runEnd(RN(r_head)) <= ex.s + 1e-12
            && (ex.run == SC_NONE || (int)(ex.run - r_head) > 0)) {
        r_head++;
    }
    while (p_head != p_tail && p_head != ex.piece && (ex.piece == SC_NONE
                || (int)(ex.piece - p_head) > 0)) {
        p_head++;
    }
    while (m_head != m_tail && m_head != ex.cur_move && (ex.cur_move == SC_NONE
                || (int)(ex.cur_move - m_head) > 0)) {
        sc_move const *m = MV(m_head);
        if (m->in.indexer_jnum != -1 && in->set_unlock && m_head + 1 == m_tail) {
            /* the last move: nothing to wait at, lock now */
            in->set_unlock(m->in.indexer_jnum, 0);
        }
        if (m->in.kind == SC_MOVE_JOINT) {
            njoint_moves--;
            jend_pending = 1;
            memcpy(jend_buf, m->in.jend, sizeof(jend_buf));
        }
        m_head++;
    }
}

static void finishAll(sc_cycle_in const *in)
{
    /* at rest at the end of the queue: every move is done */
    ex.run = SC_NONE;
    ex.piece = SC_NONE;
    ex.cur_move = SC_NONE;
    dropDone(in);
    r_head = r_tail;
    p_head = p_tail;
}

static void locate(sc_cycle_in const *in)
{
    if (ex.rev) {
        /* back over the pieces kept; no outputs are set again */
        if (p_tail == p_hist) {
            return;
        }
        if (ex.piece == SC_NONE || (int)(ex.piece - p_hist) < 0 || (int)(ex.piece - p_tail) >= 0) {
            ex.piece = p_tail - 1;
        }
        while (ex.piece != p_hist && (ex.s < PC(ex.piece)->S0
                    || (ex.s == PC(ex.piece)->S0 && ex.v > 0.0))) {
            ex.piece--;
        }
        while (ex.piece + 1 != p_tail && ex.s > pieceEnd(PC(ex.piece))) {
            ex.piece++;
        }
        ex.cur_move = PC(ex.piece)->move;
        return;
    }
    if (p_head == p_tail) {
        return;
    }
    if (ex.piece == SC_NONE || (int)(ex.piece - p_head) < 0) {
        ex.piece = p_head;
    }
    if (ex.mode == EX_TAP) {
        /* past the bottom of the tap or above its start, still in it */
        ex.piece = RN(ex.run)->p0;
    }
    while (ex.mode != EX_TAP && ex.piece + 1 != p_tail && ex.s >= pieceEnd(PC(ex.piece))
            && PC(ex.piece + 1)->L >= 0.0 && ex.s >= PC(ex.piece + 1)->S0) {
        if (ex.s == pieceEnd(PC(ex.piece)) && ex.v <= 0.0) {
            break;
        }
        ex.piece++;
    }
    unsigned mi = PC(ex.piece)->move;
    if (mi != ex.cur_move) {
        sc_move *m = MV(mi);
        ex.cur_move = mi;
        if (!m->dio_done) {
            m->dio_done = 1;
            if (in->toggle_dio) {
                in->toggle_dio(&m->in.syncdio);
            }
        }
    }
}

/* the pose and tangent at s on piece p */
static void poseAt(sc_piece const *p, double s, sc_vec *pos, sc_vec *d1)
{
    sc_move const *m = MV(p->move);
    if (m->in.kind == SC_MOVE_TAP) {
        /* past the bottom and above the start while it taps, at the start
         * before and after */
        double x = ex.mode == EX_TAP ? s - p->S0 : 0.0;
        int i;
        for (i = 0; i < SC_NAX; i++) {
            pos->v[i] = m->in.geom.p0.v[i] + m->in.geom.g.v[i] * x;
            if (d1) {
                d1->v[i] = m->in.geom.g.v[i];
            }
        }
        return;
    }
    scGeomEval(p->geom, p->u0 + (s - p->S0), pos, d1, 0);
}

/* the joints of joint interpolated move m at s on its piece p */
static void jointsAt(sc_piece const *p, sc_move const *m, double s, double *j)
{
    double f = (p->u0 + (s - p->S0)) / m->in.geom.L;
    int i;
    f = mx(0.0, mn(1.0, f));
    for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
        j[i] = m->in.jstart[i] + f * (m->in.jend[i] - m->in.jstart[i]);
    }
}

static void clearAll(void)
{
    EmcPose here;
    if (ex.piece != SC_NONE && p_head != p_tail) {
        sc_vec v;
        poseAt(PC(ex.piece), ex.s, &v, 0);
        scPoseFromVec(&here, &v);
    } else {
        here = goal;
    }
    double s = ex.s;
    scReset(&here);
    ex.s = s;
}

/* ------------------------------------------------------------ backwards */

int scSetReverse(int rev)
{
    rev = rev != 0;
    if (rev == ex.rev) {
        return 0;
    }
    if (ex.v != 0.0 || ex.a != 0.0 || ex.mode != EX_PATH || ex.index_wait) {
        return -1;
    }
    if (rev) {
        /* the speeds allowed at the run starts are kept from the run the
         * motion is in on; those of the runs it goes back into are not */
        unsigned front = ex.run != SC_NONE ? ex.run : r_head;
        if (front == r_tail && r_tail != r_hist) {
            front = r_tail - 1;
        }
        if (!ex.front_set || (int)(front - ex.rev_front) > 0) {
            ex.rev_front = front;
            ex.front_set = 1;
        }
        ex.rebuilding = 0;
        /* the speeds allowed running back, before it starts */
        if (r_tail != r_hist) {
            ex.hr_busy = 1;
            ex.hr_r = r_hist;
            ex.hr_end = r_tail - 1;
        }
    } else if (ex.front_set && r_tail != r_hist) {
        /* work them out again from there back to the motion before it
         * runs forwards */
        ex.rebuilding = 1;
        ex.rb_r = (int)(ex.rev_front - r_tail) >= 0 ? r_tail - 1 : ex.rev_front;
        ex.rb_lo = r_head;
    }
    if (!rev) {
        ex.hr_busy = 0;
    }
    ex.rev = rev;
    last_lay.valid = 0;
    ex.run = SC_NONE;
    ex.waiting = 0;
    ex.force = 0;
    ex.j = 0.0;
    return 0;
}

static void rebuildWork(int budget)
{
    while (ex.rebuilding && budget-- > 0) {
        if ((int)(ex.rb_r - r_tail) < 0 && (int)(ex.rb_r - r_head) >= 0) {
            RN(ex.rb_r)->Hb = hbCompute(ex.rb_r);
        }
        if (ex.rb_r == ex.rb_lo || (int)(ex.rb_r - r_head) <= 0) {
            ex.rebuilding = 0;
            ex.front_set = 0;
            break;
        }
        ex.rb_r--;
    }
}

/* the run the motion is in or at the end of, running backwards */
static unsigned revFind(void)
{
    unsigned r = ex.rhint;
    if (r_tail == r_hist) {
        return SC_NONE;
    }
    if ((int)(r - r_hist) < 0) {
        r = r_hist;
    }
    if ((int)(r - r_tail) >= 0) {
        r = r_tail - 1;
    }
    while (r != r_hist && RN(r)->S0 >= ex.s - 1e-12) {
        r--;
    }
    while (r + 1 != r_tail && runEnd(RN(r)) < ex.s - 1e-12) {
        r++;
    }
    if (RN(r)->S0 >= ex.s - 1e-12 || runEnd(RN(r)) < ex.s - 1e-9) {
        return SC_NONE;
    }
    return r;
}

/* back into run r from its end, or from where the motion is in it */
static void revEnter(unsigned r, sc_cycle_in const *in)
{
    sc_run *R = RN(r);
    R->entered = 1;
    ex.run = r;
    ex.rhint = r;
    ex.s = mn(ex.s, runEnd(R));
    /* the moves from here on are to run again, also when the motion only
     * goes back within the run it was in */
    if ((int)(r - r_head) < 0) {
        r_head = r;
    }
    if ((int)(R->p0 - p_head) < 0) {
        p_head = R->p0;
    }
    if ((int)(PC(R->p0)->move - m_head) < 0) {
        m_head = PC(R->p0)->move;
    }
    if (replan(in) != 0) {
        haltHere(R);
    }
}

static void revCycle(sc_cycle_in const *in, double t)
{
    int k;
    if (ex.run != SC_NONE) {
        double cap = softCap(RN(ex.run), in);
        double hb = revEndTarget(ex.run, in);
        int again = ex.force
            || (ex.prof.halt && cap > 0.0)
            || fabs(cap - ex.cap_planned) > 2e-3 * mx(cap, ex.cap_planned) + 1e-9
            || (ex.end_bound && hb > ex.hb_planned * (1.0 + 1e-4) + 1e-9)
            || hb < ex.hb_planned * (1.0 - 1e-6) - 1e-9;
        if (again && replan(in) != 0 && ex.force) {
            /* the old profile is for a run that changed */
            haltHere(RN(ex.run));
        }
    }
    for (k = 0; k < 10000 && t > 0.0; k++) {
        if (ex.run == SC_NONE) {
            /* at rest: back into the run that ends here */
            unsigned r;
            if (in->pausing || in->aborting || ex.hr_busy) {
                break;
            }
            r = revFind();
            if (r == SC_NONE || !revOk(r)) {
                break;
            }
            ex.v = ex.a = 0.0;
            revEnter(r, in);
            continue;
        }
        sc_run const *R = RN(ex.run);
        double nt = ex.prof_t + t;
        if (ex.prof.halt || nt <= ex.prof.T) {
            double ds;
            ex.prof_t = mn(nt, ex.prof.T);
            scProfEval(&ex.prof, ex.prof_t, &ds, &ex.v, &ex.a, &ex.j);
            ex.s = ex.prof_s0 - ds;
            if (ex.prof.halt && ex.prof_t >= ex.prof.T) {
                ex.v = ex.a = ex.j = 0.0;
            }
            if (ex.s < R->S0 - 1e-12) {
                /* a halt ran past the start of the run */
                if (revOn(ex.run)) {
                    revEnter(ex.run - 1, in);
                } else {
                    sc_print("scurve: stopped %g before the start\n", R->S0 - ex.s);
                    ex.s = R->S0;
                    ex.v = ex.a = ex.j = 0.0;
                    ex.run = SC_NONE;
                }
            }
            break;
        }
        t = nt - ex.prof.T;
        ex.s = ex.prof_s0 - ex.prof.D;
        ex.v = ex.prof.v1;
        ex.a = 0.0;
        if (ex.s > R->S0 + 1e-9) {
            if (replan(in) != 0) {
                haltHere(R);
            }
            continue;
        }
        ex.s = R->S0;
        if (ex.v <= 0.0 || !revOn(ex.run)) {
            /* stopped at a knot: on back from rest, if it can */
            ex.v = ex.j = 0.0;
            ex.run = SC_NONE;
            break;
        }
        revEnter(ex.run - 1, in);
    }
}

void scCycle(sc_cycle_in const *in, sc_cycle_out *out)
{
    double t = in->dt;
    int k;
    memset(out, 0, sizeof(*out));

    if (in->aborting && ex.v == 0.0 && fabs(ex.a) <= 1e-9) {
        double jstop[EMCMOT_MAX_JOINTS];
        int joint = 0;
        if (ex.piece != SC_NONE && p_head != p_tail) {
            sc_piece const *p = PC(ex.piece);
            sc_move const *m = MV(p->move);
            if (m->in.kind == SC_MOVE_JOINT) {
                jointsAt(p, m, ex.s, jstop);
                joint = 1;
            }
        }
        clearAll();
        out->abort_done = 1;
        if (joint) {
            /* the machine is where the joints put it, not on the chord */
            out->joint_abort = 1;
            out->joint_end_valid = 1;
            memcpy(out->joint_end, jstop, sizeof(jstop));
        }
    }
    hbWork(SC_HB_BUDGET);
    rebuildWork(SC_HB_BUDGET);
    hrWork(SC_HB_BUDGET);
    spindleRead(in);

    int consumed = 0;
    if (ex.rev) {
        revCycle(in, t);
        consumed = 1;
    } else if (ex.run != SC_NONE && ex.mode != EX_PATH) {
        consumed = modeStep(in, t, out);
    }

    if (!consumed && ex.run != SC_NONE) {
        double cap = softCap(RN(ex.run), in);
        int again = ex.force
            || (ex.prof.halt && cap > 0.0)
            || fabs(cap - ex.cap_planned) > 2e-3 * mx(cap, ex.cap_planned) + 1e-9
            || (ex.end_bound && hbNext(ex.run) > ex.hb_planned * (1.0 + 1e-4) + 1e-9)
            || (!in->stepping != !ex.step_planned && ex.mode == EX_PATH);
        if (again && replan(in) != 0 && ex.force) {
            sc_run const *R = RN(ex.run);
            if (!ex.prof.halt && fabs(ex.prof_s0 + ex.prof.D - runEnd(R)) <= 1e-9 * (1.0 + runEnd(R))
                    && ex.prof.v1 <= hbNext(ex.run) * (1.0 + 1e-6) + 1e-9) {
                /* only the speed allowed after the run changed, and the
                 * profile still ends within it: near the end of the run
                 * no new one may fit, keep it */
                ex.force = 0;
            } else {
                /* the old profile is for a run that changed */
                haltHere(R);
            }
        }
    }

    for (k = 0; k < 10000 && t > 0.0 && !consumed; k++) {
        if (ex.mode != EX_PATH && ex.run != SC_NONE) {
            /* a run entered within the cycle follows the spindle */
            if (modeStep(in, t, out)) {
                break;
            }
            continue;
        }
        if (ex.run == SC_NONE) {
            /* at rest: start the next run that begins here */
            unsigned r;
            for (r = r_head; r != r_tail && runEnd(RN(r)) <= ex.s + 1e-12; r++) {
            }
            /* a pause waits, except for a thread whose index is asked for
             * already: the spindle does not wait for it (stock tp alike) */
            int armed = ex.index_wait && r != r_tail && RN(r)->sync == TC_SYNC_POSITION;
            if (r == r_tail || (in->pausing && !armed) || in->aborting || ex.rebuilding) {
                break;
            }
            ex.v = 0.0;
            if (enterRun(r, in) != 0) {
                break;
            }
            continue;
        }
        double nt = ex.prof_t + t;
        sc_run const *R = RN(ex.run);
        if (ex.prof.halt || nt <= ex.prof.T) {
            double ds;
            ex.prof_t = mn(nt, ex.prof.T);
            scProfEval(&ex.prof, ex.prof_t, &ds, &ex.v, &ex.a, &ex.j);
            ex.s = ex.prof_s0 + ds;
            if (ex.prof.halt && ex.prof_t >= ex.prof.T) {
                ex.v = ex.a = ex.j = 0.0;
            }
            if (ex.s > runEnd(R) + 1e-12) {
                /* a halt ran past the end of the run: on into the next */
                if (ex.run + 1 == r_tail) {
                    /* told when more than rounding over the path so far */
                    if (ex.s - runEnd(R) > 1e-9 * (1.0 + fabs(runEnd(R)))) {
                        sc_print("scurve: stopped %g past the end\n", ex.s - runEnd(R));
                    }
                    ex.s = runEnd(R);
                    ex.v = ex.a = ex.j = 0.0;
                    ex.run = SC_NONE;
                } else if (enterRun(ex.run + 1, in) != 0) {
                    ex.run = SC_NONE;
                    ex.v = ex.a = 0.0;
                }
            }
            break;
        }
        /* the profile ends within this cycle, which is at the end of the
         * run unless it was not planned to it */
        t = nt - ex.prof.T;
        ex.s = ex.prof_s0 + ex.prof.D;
        ex.v = ex.prof.v1;
        ex.a = 0.0;
        if (ex.s < runEnd(R) - 1e-9) {
            if (replan(in) != 0) {
                haltHere(R);
            }
            continue;
        }
        if (ex.run + 1 == r_tail) {
            ex.s = runEnd(R);
            ex.v = 0.0;
            ex.j = 0.0;
            ex.run = SC_NONE;
            break;
        }
        if (enterRun(ex.run + 1, in) != 0) {
            /* held at a gate, which only a stop leads to */
            ex.run = SC_NONE;
            ex.v = 0.0;
            break;
        }
    }

    locate(in);
    if (ex.run == SC_NONE && ex.v == 0.0 && !ex.waiting && !ex.rev) {
        unsigned r;
        for (r = r_head; r != r_tail && runEnd(RN(r)) <= ex.s + 1e-12; r++) {
        }
        if (r == r_tail) {
            finishAll(in);
        }
    }
    if (!ex.rev) {
        dropDone(in);
    }

    /* status */
    out->v = fabs(ex.v);
    out->a = ex.v < 0.0 ? -ex.a : ex.a;
    out->j = ex.v < 0.0 ? -ex.j : ex.j;
    out->depth = scDepth();
    out->done = out->depth == 0 && ex.v == 0.0;
    if (out->done) {
        /* the queue ran empty (a dwell, the end of a program): the
         * spindle turns on while the motion stands, so a synchronized
         * move after waits for the index again, as with stock tp. Going
         * on in step took the second of two taps with a dwell between
         * 15 mm the wrong way at full speed to catch up */
        ex.synced = 0;
    }
    out->spindle_sync = ex.synced;
    if (ex.mode == EX_TRACK && ex.run != SC_NONE && !ex.rev) {
        /* how far the motion is from where the spindle puts it, once it
         * has caught up with it, at its speed: the target from the spindle read at the
         * start of the cycle, the motion's position at its end */
        double e = ex.s - syncTarget() - ex.vrev * ex.sync_upr * in->dt;
        double vt = ex.vrev * ex.sync_upr;
        if (fabs(e) <= SC_LOCK_REV * fabs(ex.sync_upr)
                && fabs(ex.v - vt) <= SC_LOCK_REV * fabs(vt) + 1e-9) {
            ex.locked = 1;
        }
        if (ex.locked) {
            out->tracking = 1;
            out->sync_err = e;
        }
    } else {
        ex.locked = 0;
    }
    out->wait_atspeed = ex.atspeed_wait;
    out->wait_index = ex.index_wait ? 1 + ex.index_id : 0;
    if (jend_pending && !out->joint_end_valid) {
        out->joint_end_valid = 1;
        memcpy(out->joint_end, jend_buf, sizeof(jend_buf));
    }
    jend_pending = 0;
    if (ex.piece != SC_NONE && p_head != p_tail) {
        sc_piece const *p = PC(ex.piece);
        sc_move const *m = MV(p->move);
        sc_vec pos, d1;
        poseAt(p, ex.s, &pos, &d1);
        scPoseFromVec(&out->pos, &pos);
        if (m->in.kind == SC_MOVE_JOINT) {
            out->njoints = m->in.njoints;
            jointsAt(p, m, ex.s, out->joints);
        }
        double n = sqrt(d1.v[0] * d1.v[0] + d1.v[1] * d1.v[1] + d1.v[2] * d1.v[2]);
        if (n > 1e-12) {
            out->dir.x = d1.v[0] / n;
            out->dir.y = d1.v[1] / n;
            out->dir.z = d1.v[2] / n;
        }
        out->active = 1;
        out->id = m->in.id;
        out->tag = m->in.tag;
        out->canon_type = m->in.canon_type;
        out->enables = m->in.enables;
        out->reqvel = m->in.vel;
        out->dist_to_go = mx(0.0, pieceEnd(PC(m->own)) - ex.s);
        scPoseFromVec(&out->move_end,
                m->in.kind == SC_MOVE_TAP ? &m->in.geom.p0 : &m->in.geom.p1);
        out->active_depth = p->geom == &m->blend ? 2 : 1;
    } else {
        out->pos = goal;
        out->move_end = goal;
    }
}
