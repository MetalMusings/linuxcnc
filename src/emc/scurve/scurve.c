/********************************************************************
* Description: scurve.c
*   Jerk limited trajectory planner, loaded with [TRAJ]TPMOD=scurvemod.
*
*   This file is the planner interface motion calls (tp.h); the planning
*   is in sc_plan.c, the geometry in sc_geom.c and the one dimensional
*   profiles in sc_prof.c.
*
*   Not supported yet, and refused when queued: spindle position
*   synchronized moves (G33, G33.1, G76), joint interpolated moves and
*   running the program backwards.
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

/* ------------------------------------------------------------ setup */

static void readLimits(TP_STRUCT const * const tp)
{
    sc_axlim ax;
    int i;
    for (i = 0; i < SC_NAX; i++) {
        ax.vel[i] = _axis_get_vel_limit ? _axis_get_vel_limit(i) : 0.0;
        ax.acc[i] = _axis_get_acc_limit ? _axis_get_acc_limit(i) : 0.0;
        ax.jerk[i] = _axis_get_jerk_limit ? _axis_get_jerk_limit(i) : 0.0;
        if (ax.jerk[i] <= 0.0 && emcmotStatus && emcmotStatus->jerk > 0.0) {
            /* no axis jerk set: the [TRAJ] jerk */
            ax.jerk[i] = emcmotStatus->jerk;
        }
        if (ax.acc[i] > 0.0 && tp->cycleTime > 0.0
                && (ax.jerk[i] <= 0.0 || ax.jerk[i] > ax.acc[i] / tp->cycleTime)) {
            /* no jerk limit (the [TRAJ] default is 1e9), or one higher than
             * the servo can tell: full acceleration within a cycle, which
             * is the trapezoidal profile as the servo sees it */
            ax.jerk[i] = ax.acc[i] / tp->cycleTime;
        }
    }
    scSetAxisLimits(&ax);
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
    return TP_ERR_OK;
}

/* ------------------------------------------------------------ queueing */

static int refuse(TP_STRUCT const * const tp, char const *what)
{
    rtapi_print_msg(RTAPI_MSG_ERR, "scurve: %s is not supported yet (line %d)\n", what,
            tp->nextId);
    return TP_ERR_FAIL;
}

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
    if (tp->syncdio.anychanged) {
        m->syncdio = tp->syncdio;
        tpClearDIOs(tp);
    } else {
        m->syncdio.anychanged = 0;
    }
    readLimits(tp);
    if (scAddMove(m) != 0) {
        return TP_ERR_FAIL;
    }
    tp->goalPos = end;
    tp->queue_end_joints_valid = 0;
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
    (void)acc;
    (void)ini_maxjerk;
    if (!tp || tp->aborting) {
        return TP_ERR_FAIL;
    }
    if (tp->synchronized == TC_SYNC_POSITION) {
        return refuse(tp, "spindle synchronized motion (G33, G76)");
    }
    memset(&m, 0, sizeof(m));
    if (scGeomLine(&m.geom, &tp->goalPos, &end) != 0) {
        return TP_ERR_ZERO_LENGTH;
    }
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
    (void)acc;
    (void)ini_maxjerk;
    if (!tp || tp->aborting) {
        return TP_ERR_FAIL;
    }
    if (tp->synchronized == TC_SYNC_POSITION) {
        return refuse(tp, "spindle synchronized motion (G33, G76)");
    }
    memset(&m, 0, sizeof(m));
    if (scGeomArc(&m.geom, &tp->goalPos, &end, &center, &normal, turn) != 0) {
        return TP_ERR_ZERO_LENGTH;
    }
    return queueMove(tp, &m, end, canon_motion_type, vel, ini_maxvel, vlimit_scale, enables,
            atspeed, -1, tag);
}

int tpAddRigidTap(TP_STRUCT * const tp, EmcPose end, double vel, double ini_maxvel,
        double acc, double ini_maxjerk, unsigned char enables, double scale,
        struct state_tag_t tag)
{
    (void)end;
    (void)vel;
    (void)ini_maxvel;
    (void)acc;
    (void)ini_maxjerk;
    (void)enables;
    (void)scale;
    (void)tag;
    return refuse(tp, "rigid tapping (G33.1)");
}

int tpAddJointLine(TP_STRUCT * const tp, const double *start, const double *end,
        int num_joints, EmcPose world_end, int canon_motion_type,
        double vel, double ini_maxvel, double acc, double ini_maxjerk,
        unsigned char enables, struct state_tag_t tag)
{
    (void)start;
    (void)end;
    (void)num_joints;
    (void)world_end;
    (void)canon_motion_type;
    (void)vel;
    (void)ini_maxvel;
    (void)acc;
    (void)ini_maxjerk;
    (void)enables;
    (void)tag;
    return refuse(tp, "joint interpolated motion");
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

    scCycle(&in, &out);

    if (out.abort_done) {
        tp->aborting = 0;
        tp->pausing = 0;
        tp->synchronized = 0;
        tp->reverse_run = 0;
        tp->spindle.waiting_for_index = MOTION_INVALID_ID;
        tp->spindle.waiting_for_atspeed = MOTION_INVALID_ID;
    }
    tp->currentPos = out.pos;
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
        emcmotStatus->spindleSync = 0;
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
    (void)angular_offset_degrees;
    if (!tp) {
        return TP_ERR_FAIL;
    }
    if (sync) {
        tp->synchronized = mode ? TC_SYNC_VELOCITY : TC_SYNC_POSITION;
        tp->uu_per_rev = sync;
        tp->spindle.spindle_num = spindle;
    } else {
        tp->synchronized = 0;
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

int tpGetJointPos(TP_STRUCT const * const tp, double * const joints)
{
    (void)tp;
    (void)joints;
    return 0;
}

int tpTakeJointEnd(TP_STRUCT * const tp, double * const joints)
{
    (void)tp;
    (void)joints;
    return 0;
}

int tpJointSegmentsQueued(TP_STRUCT const * const tp)
{
    (void)tp;
    return 0;
}

int tpGetQueueEndJoints(TP_STRUCT const * const tp, double * const joints)
{
    (void)tp;
    (void)joints;
    return 0;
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

int tpSetRunDir(TP_STRUCT * const tp, tc_direction_t dir)
{
    if (!tp) {
        return TP_ERR_FAIL;
    }
    if (dir == TC_DIR_FORWARD) {
        tp->reverse_run = TC_DIR_FORWARD;
        return TP_ERR_OK;
    }
    /* running backwards is not supported yet */
    return TP_ERR_FAIL;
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
    hal_ready(comp_id);
    return 0;
}

void rtapi_app_exit(void)
{
    hal_exit(comp_id);
}
