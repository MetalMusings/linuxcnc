/********************************************************************
* Description: scurve.c
*   Jerk-limited trajectory planner, loaded with [TRAJ]TPMOD=scurvemod.
*
*   This file is the planner interface motion calls (tp.h); the planning
*   is in sc_plan.c, the geometry in sc_geom.c and the one dimensional
*   profiles in sc_prof.c.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#include <rtapi.h>
#include <rtapi_app.h>
#include <rtapi_math.h>
#include <rtapi_string.h>
#include <hal.h>
#include <posemath.h>
#include <emcpose.h>
#include "../motion/motion.h"
#include "../tp/tp.h"
#include "sc_plan.h"

MODULE_LICENSE("GPL");

static emcmot_status_t *emcmotStatus;
static emcmot_config_t *emcmotConfig;

static void (*_DioWrite)(int, char);
static void (*_AioWrite)(int, double);
static void (*_SetRotaryUnlock)(int, int);
static int (*_GetRotaryIsUnlocked)(int);
static double (*_axis_get_vel_limit)(int);
static double (*_axis_get_acc_limit)(int);
static double (*_axis_get_jerk_limit)(int);

/* the joints of the joint interpolated move under way */
static int joints_n;
static double joints_now[EMCMOT_MAX_JOINTS];

/* ---------------------------------------------------------- monitor */

/* Checks the positions the planner gives, cycle by cycle, against the
 * axis limits it keeps to, and the thread's error against the spindle,
 * on HAL pins: a planner error shows on a running machine too. */
static struct {
    hal_uint_t limit_count;     /* cycles an axis went over a limit */
    hal_real_t vel_ratio;       /* highest share of a limit seen */
    hal_real_t acc_ratio;
    hal_real_t jerk_ratio;
    hal_real_t sync_err;        /* the thread's error now, 0 when not following */
    hal_real_t sync_err_max;    /* and its largest size */
    hal_bool_t reset;           /* clears the counts and maxima */
    hal_real_t cycle_time;      /* seconds the planner took this cycle */
    hal_real_t cycle_time_max;  /* and the most it took in one cycle */
    hal_real_t queue_time_max;  /* the most queueing one move took */
    hal_bool_t joint_limits;    /* the planner bounds the joints itself */
    hal_uint_t kins_failures;   /* pieces the inverse failed on */
} *mon;

/* the planner's own share of motion-controller and of the command
 * handler, on the clock HAL times its functions with */
static int mon_ok;
static double mon_tc, mon_tq;

static void monTimes(long long t0, long long t1, int queue)
{
    double t = (t1 - t0) * 1e-9;
    if (!mon_ok) {
        return;
    }
    if (hal_get_bool(mon->reset)) {
        mon_tc = mon_tq = 0.0;
    }
    if (queue) {
        if (t > mon_tq) mon_tq = t;
        hal_set_real(mon->queue_time_max, mon_tq);
        return;
    }
    if (t > mon_tc) mon_tc = t;
    hal_set_real(mon->cycle_time, t);
    hal_set_real(mon->cycle_time_max, mon_tc);
}
static unsigned mon_count;
static double mon_v, mon_a, mon_j, mon_e;
static sc_axlim mon_ax;
static double mon_h[3][SC_NAX];
static int mon_n;               /* positions in mon_h that follow on */
static int mon_told;

static void monForget(void)
{
    mon_n = 0;
}

static void monStep(sc_cycle_out const *out, double dt)
{
    sc_vec p;
    double rv = 0.0, ra = 0.0, rj = 0.0, bv = 0.0, ba = 0.0, bj = 0.0;
    int i, ax = -1;
    char what = 0;
    if (!mon_ok || dt <= 0.0) {
        return;
    }
    if (hal_get_bool(mon->reset)) {
        mon_count = 0;
        mon_v = mon_a = mon_j = mon_e = 0.0;
        mon_told = 0;
    }
    if (out->tracking && fabs(out->sync_err) > mon_e) {
        mon_e = fabs(out->sync_err);
    }
    hal_set_real(mon->sync_err, out->tracking ? out->sync_err : 0.0);
    hal_set_real(mon->sync_err_max, mon_e);
    if (out->njoints > 0) {
        /* the joints keep to their own limits there */
        monForget();
        return;
    }
    scVecFromPose(&p, &out->pos);
    for (i = 0; i < SC_NAX && mon_n >= 3; i++) {
        double d1 = p.v[i] - mon_h[0][i];
        double d2 = d1 - (mon_h[0][i] - mon_h[1][i]);
        double d3 = d2 - (mon_h[0][i] - 2.0 * mon_h[1][i] + mon_h[2][i]);
        double v = mon_ax.vel[i] > 0.0 ? fabs(d1) / dt / mon_ax.vel[i] : 0.0;
        double a = mon_ax.acc[i] > 0.0 ? fabs(d2) / (dt * dt) / mon_ax.acc[i] : 0.0;
        double j = mon_ax.jerk[i] > 0.0 ? fabs(d3) / (dt * dt * dt) / mon_ax.jerk[i] : 0.0;
        if (v > rv) rv = v;
        if (a > ra) ra = a;
        if (j > rj) rj = j;
        if (ax < 0 && (v > 1.0 + 1e-6 || a > 1.0 + 1e-4 || j > 1.0 + 1e-3)) {
            ax = i;
            what = v > 1.0 + 1e-6 ? 'v' : a > 1.0 + 1e-4 ? 'a' : 'j';
            bv = v;
            ba = a;
            bj = j;
        }
    }
    if (rv > mon_v) mon_v = rv;
    if (ra > mon_a) mon_a = ra;
    if (rj > mon_j) mon_j = rj;
    if (ax >= 0) {
        mon_count++;
        if (!mon_told) {
            rtapi_print_msg(RTAPI_MSG_ERR, "scurvemod: axis %d over its %s limit "
                    "(velocity %.3f, acceleration %.3f, jerk %.3f of it) in move %d\n",
                    ax, what == 'v' ? "velocity" : what == 'a' ? "acceleration" : "jerk",
                    bv, ba, bj, out->id);
            mon_told = 1;
        }
    }
    hal_set_uint(mon->limit_count, mon_count);
    hal_set_real(mon->vel_ratio, mon_v);
    hal_set_real(mon->acc_ratio, mon_a);
    hal_set_real(mon->jerk_ratio, mon_j);
    memcpy(mon_h[2], mon_h[1], sizeof(mon_h[0]));
    memcpy(mon_h[1], mon_h[0], sizeof(mon_h[0]));
    memcpy(mon_h[0], p.v, sizeof(mon_h[0]));
    if (mon_n < 3) {
        mon_n++;
    }
}

void tpMotFunctions(void (*pDioWrite)(int, char)
                   ,void (*pAioWrite)(int, double)
                   ,void (*pSetRotaryUnlock)(int, int)
                   ,int (*pGetRotaryIsUnlocked)(int)
                   ,double (*paxis_get_vel_limit)(int)
                   ,double (*paxis_get_acc_limit)(int)
                   ,double (*paxis_get_jerk_limit)(int)
                   )
{
    _DioWrite = pDioWrite;
    _AioWrite = pAioWrite;
    _SetRotaryUnlock = pSetRotaryUnlock;
    _GetRotaryIsUnlocked = pGetRotaryIsUnlocked;
    _axis_get_vel_limit = paxis_get_vel_limit;
    _axis_get_acc_limit = paxis_get_acc_limit;
    _axis_get_jerk_limit = paxis_get_jerk_limit;
}

void tpMotData(emcmot_status_t *pstatus, emcmot_config_t *pconfig)
{
    emcmotStatus = pstatus;
    emcmotConfig = pconfig;
}

/* the kinematics, from a motion that gives it */
static tp_kins_t kins;
static int have_kins;

void tpMotKins(tp_kins_t const *k)
{
    have_kins = k && k->inverse && k->joints && k->identity;
    if (have_kins) {
        kins = *k;
    }
}

static int kinsInverse(sc_vec const *p, double *q)
{
    EmcPose pose;
    double j[EMCMOT_MAX_JOINTS];
    int i, n = kins.joints(), r;
    scPoseFromVec(&pose, p);
    for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
        j[i] = i < n && i < SC_NJ ? q[i] : 0.0;
    }
    r = kins.inverse(&pose, j);
    for (i = 0; i < n && i < SC_NJ; i++) {
        q[i] = j[i];
    }
    return r;
}

static void kinsSeed(double *q)
{
    double j[EMCMOT_MAX_JOINTS];
    int i, n = kins.joints();
    if (!kins.joint_pos) {
        return;
    }
    memset(j, 0, sizeof(j));
    kins.joint_pos(j);
    for (i = 0; i < n && i < SC_NJ; i++) {
        q[i] = j[i];
    }
}

/* ------------------------------------------------------------ setup */

/* G64 R and [TRAJ]PLANNER_TYPE: 0 is the trapezoidal planner, which this
 * one is with a jerk the servo cannot tell from a step. The type the
 * machine starts in is taken as jerk-limited, as it defaults to 0 in
 * configurations that never meant the trapezoidal planner; once it
 * changes, it is followed. */
static int pt_start = -1, pt_follow;

static int trapezoidal(void)
{
    int pt;
    if (!emcmotStatus) {
        return 0;
    }
    pt = emcmotStatus->planner_type;
    if (pt_start < 0) {
        pt_start = pt;
    } else if (pt != pt_start) {
        pt_follow = 1;
    }
    return pt_follow && pt == 0;
}

/* the jerk a limit gives: the [TRAJ] jerk where it gives none, and full
 * acceleration within a cycle where that is higher than the servo can
 * tell, or the trapezoidal planner is asked for */
static double jerkOf(double jerk, double acc, double dt, int trap)
{
    if (jerk <= 0.0 && emcmotStatus && emcmotStatus->jerk > 0.0) {
        jerk = emcmotStatus->jerk;
    }
    if (acc > 0.0 && dt > 0.0 && (trap || jerk <= 0.0 || jerk > acc / dt)) {
        jerk = acc / dt;
    }
    return jerk;
}

static void readLimits(TP_STRUCT const * const tp)
{
    sc_axlim ax;
    int i, trap = trapezoidal();
    memset(&ax, 0, sizeof(ax));
    for (i = 0; i < SC_NAX; i++) {
        ax.vel[i] = _axis_get_vel_limit ? _axis_get_vel_limit(i) : 0.0;
        ax.acc[i] = _axis_get_acc_limit ? _axis_get_acc_limit(i) : 0.0;
        ax.jerk[i] = jerkOf(_axis_get_jerk_limit ? _axis_get_jerk_limit(i) : 0.0, ax.acc[i],
                tp->cycleTime, trap);
    }
    /* G64 R scales the speed the curvature allows */
    ax.curve_scale = emcmotStatus ? emcmotStatus->scurve_peak_scale : 1.0;
    scSetAxisLimits(&ax);
    if (have_kins && !kins.identity()) {
        static sc_kins k;
        int n = kins.joints();
        k.n = n < SC_NJ ? n : SC_NJ;
        k.inverse = kinsInverse;
        k.seed = kinsSeed;
        for (i = 0; i < k.n; i++) {
            k.vel[i] = kins.joint_vel_limit ? kins.joint_vel_limit(i) : 0.0;
            k.acc[i] = kins.joint_acc_limit ? kins.joint_acc_limit(i) : 0.0;
            k.jerk[i] = jerkOf(kins.joint_jerk_limit ? kins.joint_jerk_limit(i) : 0.0, k.acc[i],
                    tp->cycleTime, trap);
        }
        scSetKins(&k);
    } else {
        scSetKins(0);
    }
    if (mon) {
        unsigned f = scKinsFailures();
        hal_set_bool(mon->joint_limits, have_kins);
        if (f != hal_get_uint(mon->kins_failures)) {
            if (hal_get_uint(mon->kins_failures) == 0) {
                rtapi_print_msg(RTAPI_MSG_ERR, "scurvemod: the inverse kinematics failed along "
                        "the path: there it keeps to the axis limits only\n");
            }
            hal_set_uint(mon->kins_failures, f);
        }
    }
    mon_ax = ax;
    scSetMaxFeedScale(emcmotConfig ? emcmotConfig->maxFeedScale : 1.0);
}

static void clearStatus(void)
{
    emcmotStatus->distance_to_go = 0.0;
    emcmotStatus->requested_vel = 0.0;
    emcmotStatus->current_vel = 0.0;
    emcmotStatus->current_acc = 0.0;
    emcmotStatus->current_jerk = 0.0;
    emcmotStatus->current_dir.x = 0.0;
    emcmotStatus->current_dir.y = 0.0;
    emcmotStatus->current_dir.z = 0.0;
    emcmotStatus->spindleSync = 0;
    ZERO_EMC_POSE(emcmotStatus->dtg);
}

int tpClearDIOs(TP_STRUCT * const tp)
{
    int i;
    tp->syncdio.anychanged = 0;
    tp->syncdio.dio_mask = 0;
    tp->syncdio.aio_mask = 0;
    for (i = 0; i < EMCMOT_MAX_DIO; i++) {
        tp->syncdio.dios[i] = 0;
    }
    for (i = 0; i < EMCMOT_MAX_AIO; i++) {
        tp->syncdio.aios[i] = 0;
    }
    return TP_ERR_OK;
}

int tpClear(TP_STRUCT * const tp)
{
    scReset(&tp->currentPos);
    monForget();
    joints_n = 0;
    tp->goalPos = tp->currentPos;
    tp->queue_end_joints_valid = 0;
    tp->joint_end_valid = 0;
    tp->joint_segments_queued = 0;
    tp->nextId = 0;
    tp->execId = 0;
    struct state_tag_t tag = {0};
    tp->execTag = tag;
    tp->motionType = 0;
    tp->done = 1;
    tp->depth = tp->activeDepth = 0;
    tp->aborting = 0;
    tp->pausing = 0;
    tp->reverse_run = 0;
    tp->synchronized = 0;
    tp->uu_per_rev = 0.0;
    clearStatus();
    emcmotStatus->motionFlag |= EMCMOT_MOTION_INPOS_BIT;
    return tpClearDIOs(tp);
}

int tpInit(TP_STRUCT * const tp)
{
    tp->cycleTime = 0.0;
    tp->vLimit = 0.0;
    tp->ini_maxvel = 0.0;
    tp->ini_maxjerk = 0.0;
    tp->aLimit = 0.0;
    tp->wMax = 0.0;
    tp->wDotMax = 0.0;
    tp->spindle.offset = 0.0;
    tp->spindle.revs = 0.0;
    tp->spindle.waiting_for_index = MOTION_INVALID_ID;
    tp->spindle.waiting_for_atspeed = MOTION_INVALID_ID;
    tp->reverse_run = TC_DIR_FORWARD;
    tp->termCond = TC_TERM_COND_PARABOLIC;
    tp->tolerance = 0.0;
    ZERO_EMC_POSE(tp->currentPos);
    return tpClear(tp);
}

int tpCreate(TP_STRUCT * const tp, int _queueSize, int id)
{
    (void)id;
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->queueSize = _queueSize > 0 ? _queueSize : TP_DEFAULT_QUEUE_SIZE;
    return tpInit(tp);
}

int tpSetCycleTime(TP_STRUCT * const tp, double secs)
{
    if (!tp || secs <= 0.0) {
        return TP_ERR_FAIL;
    }
    tp->cycleTime = secs;
    return TP_ERR_OK;
}

int tpSetVmax(TP_STRUCT * const tp, double vMax, double ini_maxvel)
{
    if (!tp || vMax <= 0.0 || ini_maxvel <= 0.0) {
        return TP_ERR_FAIL;
    }
    tp->vMax = vMax;
    tp->ini_maxvel = ini_maxvel;
    return TP_ERR_OK;
}

int tpSetVlimit(TP_STRUCT * const tp, double vLimit)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->vLimit = vLimit < 0.0 ? 0.0 : vLimit;
    return TP_ERR_OK;
}

int tpSetAmax(TP_STRUCT * const tp, double aMax)
{
    if (!tp || aMax <= 0.0) {
        return TP_ERR_FAIL;
    }
    tp->aMax = aMax;
    return TP_ERR_OK;
}

int tpSetId(TP_STRUCT * const tp, int id)
{
    if (!MOTION_ID_VALID(id)) {
        rtapi_print_msg(RTAPI_MSG_ERR, "tpSetId: invalid motion id %d\n", id);
        return TP_ERR_FAIL;
    }
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->nextId = id;
    return TP_ERR_OK;
}

int tpGetExecId(TP_STRUCT * const tp)
{
    return tp ? tp->execId : TP_ERR_FAIL;
}

struct state_tag_t tpGetExecTag(TP_STRUCT * const tp)
{
    if (!tp) {
        struct state_tag_t empty = {0};
        return empty;
    }
    return tp->execTag;
}

int tpSetTermCond(TP_STRUCT * const tp, int cond, double tolerance)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    switch (cond) {
    case TC_TERM_COND_PARABOLIC:
    case TC_TERM_COND_TANGENT:
    case TC_TERM_COND_EXACT:
    case TC_TERM_COND_STOP:
        tp->termCond = cond;
        tp->tolerance = tolerance;
        return TP_ERR_OK;
    default:
        return -1;
    }
}

int tpSetCurrentPos(TP_STRUCT * const tp, EmcPose const * const pos)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    if (!emcPoseValid(pos)) {
        rtapi_print_msg(RTAPI_MSG_ERR, "scurve: invalid pose in tpSetCurrentPos\n");
        return TP_ERR_INVALID;
    }
    tp->currentPos = *pos;
    return TP_ERR_OK;
}

int tpSetPos(TP_STRUCT * const tp, EmcPose const * const pos)
{
    if (!tp || tpSetCurrentPos(tp, pos)) {
        return TP_ERR_FAIL;
    }
    tp->goalPos = *pos;
    if (scDepth() == 0) {
        scReset(pos);
    }
    monForget();
    return TP_ERR_OK;
}

int tpAddCurrentPos(TP_STRUCT * const tp, EmcPose const * const disp)
{
    if (!tp || !disp) {
        return TP_ERR_MISSING_INPUT;
    }
    if (!emcPoseValid(disp)) {
        return TP_ERR_INVALID;
    }
    emcPoseSelfAdd(&tp->currentPos, disp);
    monForget();
    return TP_ERR_OK;
}

/* ------------------------------------------------------------ queueing */

static int queueMove(TP_STRUCT * const tp, sc_move_in *m, EmcPose end, int canon_type,
        double vel, double ini_maxvel, double vlimit_scale, unsigned char enables,
        char atspeed, int indexer_jnum, struct state_tag_t tag)
{
    m->id = tp->nextId;
    m->tag = tag;
    m->canon_type = canon_type;
    m->enables = enables;
    m->atspeed = atspeed;
    m->indexer_jnum = indexer_jnum;
    m->term_cond = tp->termCond;
    m->tolerance = tp->tolerance;
    m->vel = vel;
    m->ini_maxvel = ini_maxvel;
    m->vlimit_scale = vlimit_scale;
    m->sync = tp->synchronized;
    m->uu_per_rev = tp->uu_per_rev;
    m->spindle = tp->spindle.spindle_num;
    m->angle_offset = tp->spindle.pending_offset;
    if (tp->syncdio.anychanged) {
        m->syncdio = tp->syncdio;
        tpClearDIOs(tp);
    } else {
        m->syncdio.anychanged = 0;
    }
    readLimits(tp);
    long long t0 = rtapi_get_time();
    int bad = scAddMove(m) != 0;
    monTimes(t0, rtapi_get_time(), 1);
    if (bad) {
        return TP_ERR_FAIL;
    }
    tp->goalPos = end;
    tp->queue_end_joints_valid = 0;
    if (m->kind == SC_MOVE_JOINT) {
        int i;
        for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
            tp->queue_end_joints[i] = m->jend[i];
        }
        tp->queue_end_joints_valid = 1;
    }
    tp->done = 0;
    tp->depth = scDepth();
    tp->nextId++;
    return TP_ERR_OK;
}

int tpAddLine(TP_STRUCT * const tp, EmcPose end, int canon_motion_type,
        double vel, double ini_maxvel, double acc, double ini_maxjerk,
        double vlimit_scale, unsigned char enables,
        char atspeed, int indexrotary, struct state_tag_t tag)
{
    static sc_move_in m;
    (void)ini_maxjerk;
    if (!tp || tp->aborting) {
        return TP_ERR_FAIL;
    }
    memset(&m, 0, sizeof(m));
    if (scGeomLine(&m.geom, &tp->goalPos, &end) != 0) {
        return TP_ERR_ZERO_LENGTH;
    }
    /* the acceleration canon allows along it: lower than the axes give
     * where a joint of a kinematics that is not the identity would go over
     * its own limit */
    m.acc = acc;
    return queueMove(tp, &m, end, canon_motion_type, vel, ini_maxvel, vlimit_scale, enables,
            atspeed, indexrotary, tag);
}

int tpAddCircle(TP_STRUCT * const tp, EmcPose end, PmCartesian center,
        PmCartesian normal, int turn, int canon_motion_type, double vel,
        double ini_maxvel, double acc, double ini_maxjerk,
        double vlimit_scale, unsigned char enables,
        char atspeed, struct state_tag_t tag)
{
    static sc_move_in m;
    (void)ini_maxjerk;
    if (!tp || tp->aborting) {
        return TP_ERR_FAIL;
    }
    memset(&m, 0, sizeof(m));
    if (scGeomArc(&m.geom, &tp->goalPos, &end, &center, &normal, turn) != 0) {
        return TP_ERR_ZERO_LENGTH;
    }
    /* the acceleration canon allows along it: lower than the axes give
     * where a joint of a kinematics that is not the identity would go over
     * its own limit */
    m.acc = acc;
    return queueMove(tp, &m, end, canon_motion_type, vel, ini_maxvel, vlimit_scale, enables,
            atspeed, -1, tag);
}

/*
 * A rigid tap goes in along XYZ to end following the spindle, reverses
 * the spindle there and comes out following it, reverses it again at the
 * start and goes back to the start, which the spindle took it past. The
 * queue goes on from the start.
 */
int tpAddRigidTap(TP_STRUCT * const tp, EmcPose end, double vel, double ini_maxvel,
        double acc, double ini_maxjerk, unsigned char enables, double scale,
        struct state_tag_t tag)
{
    static sc_move_in m;
    EmcPose bottom;
    (void)ini_maxjerk;
    if (!tp || tp->aborting) {
        return TP_ERR_FAIL;
    }
    bottom = tp->goalPos;
    if (tp->synchronized != TC_SYNC_POSITION) {
        rtapi_print_msg(RTAPI_MSG_ERR, "scurve: cannot add an unsynchronized rigid tap\n");
        return TP_ERR_FAIL;
    }
    if (scale <= 0.0) {
        scale = 1.0;
    }
    /* XYZ only, the rest stays */
    bottom.tran = end.tran;
    memset(&m, 0, sizeof(m));
    if (scGeomLine(&m.geom, &tp->goalPos, &bottom) != 0) {
        return TP_ERR_ZERO_LENGTH;
    }
    m.kind = SC_MOVE_TAP;
    m.tap_scale = scale;
    /* the acceleration canon allows along it: lower than the axes give
     * where a joint of a kinematics that is not the identity would go over
     * its own limit */
    m.acc = acc;
    return queueMove(tp, &m, tp->goalPos, 0, vel, ini_maxvel, 0.0, enables, 1, -1, tag);
}

/*
 * A joint interpolated move: the joints run together from start to end,
 * over the joint space length between them, which vel, ini_maxvel, acc
 * and ini_maxjerk are already the tightest joint limits along. The pose
 * the planner reports is the chord between the world poses; motion takes
 * the joints from tpGetJointPos. It stops before and after.
 */
int tpAddJointLine(TP_STRUCT * const tp, const double *start, const double *end,
        int num_joints, EmcPose world_end, int canon_motion_type,
        double vel, double ini_maxvel, double acc, double ini_maxjerk,
        unsigned char enables, struct state_tag_t tag)
{
    static sc_move_in m;
    double length = 0.0, chord, vls;
    int i;
    if (!tp || !start || !end || num_joints <= 0 || num_joints > EMCMOT_MAX_JOINTS) {
        return TP_ERR_MISSING_INPUT;
    }
    if (tp->aborting) {
        return TP_ERR_FAIL;
    }
    memset(&m, 0, sizeof(m));
    m.kind = SC_MOVE_JOINT;
    m.njoints = num_joints;
    for (i = 0; i < num_joints; i++) {
        m.jstart[i] = start[i];
        m.jend[i] = end[i];
        length += (end[i] - start[i]) * (end[i] - start[i]);
    }
    length = sqrt(length);
    if (length < TP_POS_EPSILON) {
        return TP_ERR_ZERO_LENGTH;
    }
    m.geom.type = SC_LINE;
    scVecFromPose(&m.geom.p0, &tp->goalPos);
    scVecFromPose(&m.geom.p1, &world_end);
    m.geom.L = length;
    for (i = 0; i < SC_NAX; i++) {
        m.geom.g.v[i] = (m.geom.p1.v[i] - m.geom.p0.v[i]) / length;
    }
    m.jv = ini_maxvel > 0.0 ? ini_maxvel : vel;
    m.ja = acc;
    m.jj = ini_maxjerk;
    if (m.ja <= 0.0 || m.jv <= 0.0) {
        return TP_ERR_FAIL;
    }
    if (tp->cycleTime > 0.0 && (m.jj <= 0.0 || m.jj > m.ja / tp->cycleTime)) {
        m.jj = m.ja / tp->cycleTime;
    }
    /* the max velocity slider caps the tool along the chord, as canon
     * measures a straight move: X Y Z, else U V W, else not at all */
    {
        double const *a = m.geom.p0.v, *b = m.geom.p1.v;
        chord = sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1])
                + (b[2] - a[2]) * (b[2] - a[2]));
        if (chord < TP_POS_EPSILON) {
            chord = sqrt((b[6] - a[6]) * (b[6] - a[6]) + (b[7] - a[7]) * (b[7] - a[7])
                    + (b[8] - a[8]) * (b[8] - a[8]));
        }
        vls = chord < TP_POS_EPSILON ? 0.0 : length / chord;
    }
    /* no spindle synchronization along joints */
    {
        int sync = tp->synchronized;
        int r;
        tp->synchronized = TC_SYNC_NONE;
        r = queueMove(tp, &m, world_end, canon_motion_type, vel, m.jv, vls, enables, 0, -1, tag);
        tp->synchronized = sync;
        if (r != TP_ERR_OK) {
            return r;
        }
    }
    tp->joint_segments_queued = scJointMoves();
    return TP_ERR_OK;
}

/* ------------------------------------------------------------ running */

static TP_STRUCT *cur_tp;

static void toggleDio(syncdio_t *d)
{
    int i;
    if (!d->anychanged) {
        return;
    }
    for (i = 0; i < emcmotConfig->numDIO; i++) {
        if (!(d->dio_mask & (1ULL << i))) {
            continue;
        }
        if (d->dios[i] > 0) {
            _DioWrite(i, 1);
        }
        if (d->dios[i] < 0) {
            _DioWrite(i, 0);
        }
    }
    for (i = 0; i < emcmotConfig->numAIO; i++) {
        if (d->aio_mask & (1ULL << i)) {
            _AioWrite(i, d->aios[i]);
        }
    }
    d->anychanged = 0;
}

static void setUnlock(int joint, int unlock)
{
    _SetRotaryUnlock(joint, unlock);
}

static int isUnlocked(int joint)
{
    return _GetRotaryIsUnlocked(joint);
}

static double spindleRevs(int s)
{
    spindle_status_t const *st = &emcmotStatus->spindle_status[s];
    return st->direction < 0 ? -st->spindleRevs : st->spindleRevs;
}

static int indexPending(int s)
{
    return emcmotStatus->spindle_status[s].spindle_index_enable;
}

static void requestIndex(int s)
{
    emcmotStatus->spindle_status[s].spindle_index_enable = 1;
}

static void scaleSpindle(int s, double f)
{
    emcmotStatus->spindle_status[s].speed *= f;
}


int tpRunCycle(TP_STRUCT * const tp, long period)
{
    sc_cycle_in in;
    sc_cycle_out out;
    int s;
    (void)period;
    cur_tp = tp;
    memset(&in, 0, sizeof(in));
    in.dt = tp->cycleTime;
    in.feed_scale = emcmotStatus->net_feed_scale;
    in.vlimit = tp->vLimit;
    in.pausing = tp->pausing;
    in.aborting = tp->aborting;
    in.stepping = emcmotStatus->stepping;
    in.spindle_speed = emcmotStatus->spindle_status[tp->spindle.spindle_num].spindleSpeedIn;
    in.spindles_at_speed = 1;
    for (s = 0; s < emcmotConfig->numSpindles; s++) {
        if (!emcmotStatus->spindle_status[s].at_speed) {
            in.spindles_at_speed = 0;
        }
    }
    in.set_unlock = setUnlock;
    in.is_unlocked = isUnlocked;
    in.toggle_dio = toggleDio;
    in.spindle_revs = spindleRevs;
    in.index_pending = indexPending;
    in.request_index = requestIndex;
    in.scale_spindle = scaleSpindle;

    long long t0 = rtapi_get_time();
    scCycle(&in, &out);
    monTimes(t0, rtapi_get_time(), 0);
    monStep(&out, tp->cycleTime);

    joints_n = out.njoints;
    if (out.njoints > 0) {
        memcpy(joints_now, out.joints, sizeof(joints_now));
    }
    if (out.joint_end_valid) {
        memcpy(tp->joint_end, out.joint_end, sizeof(tp->joint_end));
        tp->joint_end_valid = 1;
    }
    tp->joint_segments_queued = scJointMoves();
    if (out.sync_overrun) {
        emcmotStatus->syncOverrunSpindle = out.sync_overrun;
        emcmotStatus->syncOverrunError = out.sync_overrun_by;
    }

    if (out.abort_done) {
        tp->aborting = 0;
        tp->pausing = 0;
        tp->synchronized = 0;
        tp->reverse_run = 0;
        tp->spindle.waiting_for_index = MOTION_INVALID_ID;
        tp->spindle.waiting_for_atspeed = MOTION_INVALID_ID;
    }
    tp->spindle.waiting_for_atspeed = out.wait_atspeed ? out.wait_atspeed - 1 : MOTION_INVALID_ID;
    tp->spindle.waiting_for_index = out.wait_index ? out.wait_index - 1 : MOTION_INVALID_ID;
    tp->currentPos = out.pos;
    if (out.joint_abort) {
        /* stopped in a joint interpolated move: the machine is where its
         * joints put it, which motion worked out last cycle */
        tp->currentPos = emcmotStatus->carte_pos_cmd;
        scReset(&tp->currentPos);
        monForget();
        tp->queue_end_joints_valid = 0;
    }
    tp->depth = out.depth;
    tp->activeDepth = out.active_depth;
    emcmotStatus->tcqlen = out.depth;
    if (out.active) {
        tp->execId = out.id;
        tp->execTag = out.tag;
        tp->motionType = out.canon_type;
        tp->done = 0;
        emcmotStatus->enables_queued = out.enables;
        emcmotStatus->requested_vel = out.reqvel;
        emcmotStatus->current_vel = out.v;
        emcmotStatus->current_acc = out.a;
        emcmotStatus->current_jerk = out.j;
        emcmotStatus->current_dir = out.dir;
        emcmotStatus->distance_to_go = out.dist_to_go;
        emcmotStatus->spindleSync = out.spindle_sync;
        emcPoseSub(&out.move_end, &tp->currentPos, &emcmotStatus->dtg);
    } else {
        clearStatus();
        emcmotStatus->enables_queued = emcmotStatus->enables_new;
        tp->motionType = 0;
        tp->activeDepth = 0;
    }
    if (out.done) {
        tp->done = 1;
        tp->execId = 0;
        tp->goalPos = tp->currentPos;
        if (tp->aborting) {
            tp->aborting = 0;
        }
        tp->pausing = 0;
    }
    return out.done ? TP_ERR_WAITING : TP_ERR_OK;
}

int tpSetSpindleSync(TP_STRUCT * const tp, int spindle, double sync, int mode,
        double angular_offset_degrees)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    if (sync) {
        tp->synchronized = mode ? TC_SYNC_VELOCITY : TC_SYNC_POSITION;
        tp->uu_per_rev = sync;
        tp->spindle.spindle_num = spindle;
        /* revolutions past the index a position synchronized move starts at */
        tp->spindle.pending_offset = fabs(angular_offset_degrees) / 360.0;
    } else {
        tp->synchronized = 0;
        tp->spindle.pending_offset = 0.0;
    }
    return TP_ERR_OK;
}

int tpPause(TP_STRUCT * const tp)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->pausing = 1;
    return TP_ERR_OK;
}

int tpResume(TP_STRUCT * const tp)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->pausing = 0;
    return TP_ERR_OK;
}

int tpAbort(TP_STRUCT * const tp)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    if (!tp->aborting) {
        tpPause(tp);
        tp->aborting = 1;
    }
    return tpClearDIOs(tp);
}

int tpGetMotionType(TP_STRUCT * const tp)
{
    return tp->motionType;
}

int tpGetPos(TP_STRUCT const * const tp, EmcPose * const pos)
{
    if (!tp) {
        ZERO_EMC_POSE((*pos));
        return TP_ERR_FAIL;
    }
    *pos = tp->currentPos;
    return TP_ERR_OK;
}

int tpGetGoalPos(TP_STRUCT const * const tp, EmcPose * const pos)
{
    if (!tp) {
        ZERO_EMC_POSE((*pos));
        return TP_ERR_FAIL;
    }
    *pos = tp->goalPos;
    return TP_ERR_OK;
}

/* the joints a joint interpolated move under way commands; their count,
 * or 0 when no such move is under way */
int tpGetJointPos(TP_STRUCT const * const tp, double * const joints)
{
    int i;
    if (!tp || !joints || joints_n <= 0) {
        return 0;
    }
    for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
        joints[i] = joints_now[i];
    }
    return joints_n;
}

/* the end joints of a joint interpolated move that finished, once */
int tpTakeJointEnd(TP_STRUCT * const tp, double * const joints)
{
    int i;
    if (!tp || !joints || !tp->joint_end_valid) {
        return 0;
    }
    for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
        joints[i] = tp->joint_end[i];
    }
    tp->joint_end_valid = 0;
    return 1;
}

int tpJointSegmentsQueued(TP_STRUCT const * const tp)
{
    return tp ? scJointMoves() : 0;
}

/* where the queue ends in joint space, when the last move is a joint
 * interpolated one */
int tpGetQueueEndJoints(TP_STRUCT const * const tp, double * const joints)
{
    int i;
    if (!tp || !joints || !tp->queue_end_joints_valid) {
        return 0;
    }
    for (i = 0; i < EMCMOT_MAX_JOINTS; i++) {
        joints[i] = tp->queue_end_joints[i];
    }
    return 1;
}

int tpIsDone(TP_STRUCT * const tp)
{
    return tp ? tp->done : TP_ERR_OK;
}

int tpQueueDepth(TP_STRUCT * const tp)
{
    return tp ? tp->depth : TP_ERR_OK;
}

int tpActiveDepth(TP_STRUCT * const tp)
{
    return tp ? tp->activeDepth : TP_ERR_OK;
}

int tpSetAout(TP_STRUCT * const tp, unsigned char index, double start, double end)
{
    (void)end;
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->syncdio.anychanged = 1;
    tp->syncdio.aio_mask |= (1ULL << index);
    tp->syncdio.aios[index] = start;
    return TP_ERR_OK;
}

int tpSetDout(TP_STRUCT * const tp, int index, unsigned char start, unsigned char end)
{
    (void)end;
    if (!tp) {
        return TP_ERR_FAIL;
    }
    tp->syncdio.anychanged = 1;
    tp->syncdio.dio_mask |= (1ULL << index);
    tp->syncdio.dios[index] = start > 0 ? 1 : -1;
    return TP_ERR_OK;
}

int tpIsMoving(TP_STRUCT const * const tp)
{
    (void)tp;
    return scIsMoving();
}

/* run back over the moves done, or forwards again: only at rest */
int tpSetRunDir(TP_STRUCT * const tp, tc_direction_t dir)
{
    if (!tp || (dir != TC_DIR_FORWARD && dir != TC_DIR_REVERSE)) {
        return TP_ERR_FAIL;
    }
    if (scSetReverse(dir == TC_DIR_REVERSE) != 0) {
        return TP_ERR_FAIL;
    }
    tp->reverse_run = dir;
    return TP_ERR_OK;
}

void tpToggleDIOs(TC_STRUCT * const tc)
{
    (void)tc;
}

int tcqFull(TC_QUEUE_STRUCT const * const tcq)
{
    (void)tcq;
    return scQueueFull();
}

/* ------------------------------------------------------------ module */

EXPORT_SYMBOL(tpMotFunctions);
EXPORT_SYMBOL(tpMotData);
EXPORT_SYMBOL(tpMotKins);
EXPORT_SYMBOL(tpAbort);
EXPORT_SYMBOL(tpActiveDepth);
EXPORT_SYMBOL(tpAddCircle);
EXPORT_SYMBOL(tpAddLine);
EXPORT_SYMBOL(tpAddJointLine);
EXPORT_SYMBOL(tpGetGoalPos);
EXPORT_SYMBOL(tpGetJointPos);
EXPORT_SYMBOL(tpTakeJointEnd);
EXPORT_SYMBOL(tpJointSegmentsQueued);
EXPORT_SYMBOL(tpGetQueueEndJoints);
EXPORT_SYMBOL(tpAddRigidTap);
EXPORT_SYMBOL(tpClear);
EXPORT_SYMBOL(tpCreate);
EXPORT_SYMBOL(tpGetExecId);
EXPORT_SYMBOL(tpGetExecTag);
EXPORT_SYMBOL(tpGetMotionType);
EXPORT_SYMBOL(tpGetPos);
EXPORT_SYMBOL(tpIsDone);
EXPORT_SYMBOL(tpPause);
EXPORT_SYMBOL(tpQueueDepth);
EXPORT_SYMBOL(tpResume);
EXPORT_SYMBOL(tpRunCycle);
EXPORT_SYMBOL(tpSetAmax);
EXPORT_SYMBOL(tpSetAout);
EXPORT_SYMBOL(tpSetCycleTime);
EXPORT_SYMBOL(tpSetDout);
EXPORT_SYMBOL(tpSetId);
EXPORT_SYMBOL(tpSetPos);
EXPORT_SYMBOL(tpSetRunDir);
EXPORT_SYMBOL(tpSetSpindleSync);
EXPORT_SYMBOL(tpSetTermCond);
EXPORT_SYMBOL(tpSetVlimit);
EXPORT_SYMBOL(tpSetVmax);
EXPORT_SYMBOL(tcqFull);

EXPORT_SYMBOL(pmMatRpyConvert);
EXPORT_SYMBOL(pmMatZyxConvert);
EXPORT_SYMBOL(pmQuatRpyConvert);
EXPORT_SYMBOL(pmQuatZyxConvert);

static int comp_id;

int rtapi_app_main(void)
{
    comp_id = hal_init("scurvemod");
    if (comp_id < 0) {
        rtapi_print_msg(RTAPI_MSG_ERR, "scurvemod: hal_init() failed\n");
        return -1;
    }
    mon = hal_malloc(sizeof(*mon));
    if (!mon
            || hal_pin_new_uint(comp_id, HAL_OUT, &mon->limit_count, 0, "scurvemod.limit-count")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->vel_ratio, 0.0, "scurvemod.vel-ratio-max")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->acc_ratio, 0.0, "scurvemod.acc-ratio-max")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->jerk_ratio, 0.0, "scurvemod.jerk-ratio-max")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->sync_err, 0.0, "scurvemod.sync-error")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->sync_err_max, 0.0, "scurvemod.sync-error-max")
            || hal_pin_new_bool(comp_id, HAL_IN, &mon->reset, 0, "scurvemod.reset-max")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->cycle_time, 0.0, "scurvemod.cycle-time")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->cycle_time_max, 0.0, "scurvemod.cycle-time-max")
            || hal_pin_new_real(comp_id, HAL_OUT, &mon->queue_time_max, 0.0, "scurvemod.queue-time-max")
            || hal_pin_new_bool(comp_id, HAL_OUT, &mon->joint_limits, 0, "scurvemod.joint-limits")
            || hal_pin_new_uint(comp_id, HAL_OUT, &mon->kins_failures, 0, "scurvemod.kins-failures")) {
        rtapi_print_msg(RTAPI_MSG_ERR, "scurvemod: could not make its pins\n");
        hal_exit(comp_id);
        return -1;
    }
    mon_ok = 1;
    hal_ready(comp_id);
    return 0;
}

void rtapi_app_exit(void)
{
    hal_exit(comp_id);
}
