/********************************************************************
* Description: sc_plan.h
*   Queue and per cycle executor of the scurve planner.
*
*   The queued moves form one path. Corners within the blend tolerance
*   are replaced by quintic blends, and the path is cut into pieces, each
*   with a speed cap and tangential acceleration and jerk limits that
*   keep every axis within its own limits. Consecutive pieces with like
*   limits form a run; between runs the acceleration is zero.
*
*   A backward pass keeps, for the start of every run, the highest speed
*   from which the motion can still stop at the end of the queue. Each
*   run is planned as one jerk-limited profile from its start speed to
*   the speed planned for its end, and the per cycle executor only
*   follows that profile. A change of feed override, a pause or a move
*   added at the end replans the rest of the run from the state the
*   motion is in, and the new profile is taken only if it is feasible.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifndef SC_PLAN_H
#define SC_PLAN_H

#include "sc_geom.h"
#include "sc_prof.h"
#include "../tp/tc_types.h"

/* kinds of move */
enum {
    SC_MOVE_PATH = 0,       /* a line or an arc of the path */
    SC_MOVE_JOINT,          /* joint interpolated: the joints run together from
                             * jstart to jend; geom is the chord between the
                             * world poses, with the joint space length as its
                             * parameter */
    SC_MOVE_TAP             /* rigid tap: in along geom following the spindle,
                             * out again after reversing it, and back to the
                             * start */
};

typedef struct {
    sc_geom geom;
    int kind;
    int id;
    struct state_tag_t tag;
    int canon_type;
    unsigned char enables;
    char atspeed;
    int indexer_jnum;
    int term_cond;
    double tolerance;
    double vel;             /* requested feed */
    double ini_maxvel;      /* highest feed the machine allows for it */
    double acc;             /* highest acceleration along it canon allows, 0 for none */
    double vlimit_scale;    /* share of the max velocity slider, 0 for none */
    int sync;               /* TC_SYNC_NONE, _VELOCITY or _POSITION */
    double uu_per_rev;
    int spindle;            /* the spindle it is synchronized to */
    double angle_offset;    /* position sync: revolutions past the index it starts at */
    double tap_scale;       /* rigid tap: spindle speed out against in */
    syncdio_t syncdio;
    /* joint interpolated move */
    int njoints;
    double jstart[EMCMOT_MAX_JOINTS], jend[EMCMOT_MAX_JOINTS];
    double jv, ja, jj;      /* the joint limits along its joint space length */
} sc_move_in;

typedef struct {
    double dt;
    double feed_scale;      /* net feed scale */
    double vlimit;          /* the max velocity slider, for the moves it applies to */
    int pausing;
    int aborting;
    int stepping;           /* single block: stop at the end of each move */
    double spindle_speed;   /* revolutions per second, for feed per revolution */
    int spindles_at_speed;
    void (*set_unlock)(int joint, int unlock);
    int (*is_unlocked)(int joint);
    void (*toggle_dio)(syncdio_t *dio);
    /* spindle s, for position synchronized moves */
    double (*spindle_revs)(int s);          /* position in revolutions, signed by direction */
    int (*index_pending)(int s);            /* the index asked for has not been seen */
    void (*request_index)(int s);
    void (*scale_spindle)(int s, double f); /* rigid tap reversals */
} sc_cycle_in;

typedef struct {
    EmcPose pos;
    double v, a, j;
    PmCartesian dir;        /* unit tangent of XYZ */
    int active;             /* a move is under way */
    int id;
    struct state_tag_t tag;
    int canon_type;
    unsigned char enables;
    double reqvel;
    double dist_to_go;
    EmcPose move_end;
    int depth;              /* moves queued, the one under way included */
    int active_depth;
    int done;               /* nothing queued and at rest */
    int abort_done;         /* an abort finished this cycle */
    int spindle_sync;       /* following a spindle by position */
    int tracking;           /* following it now, caught up with it */
    double sync_err;        /* then the motion's distance ahead of the spindle's target */
    int wait_atspeed;       /* 1 + the id of a move waiting for at-speed, or 0 */
    int wait_index;         /* 1 + the id of a move waiting for the index, or 0 */
    int sync_overrun;       /* 1 + the spindle a synchronized move cannot keep up with */
    double sync_overrun_by; /* by how much, units per second */
    int njoints;            /* a joint interpolated move is under way: its joints */
    double joints[EMCMOT_MAX_JOINTS];
    int joint_end_valid;    /* one finished, or an abort stopped in one: its last joints */
    double joint_end[EMCMOT_MAX_JOINTS];
    int joint_abort;        /* the abort stopped in a joint interpolated move */
} sc_cycle_out;

/* The kinematics the joints of the path are bounded through, n 0 for
 * none (the identity: the axis limits are the joint limits). inverse
 * reads q as the seed; seed, if not null, gives the joints the machine
 * stands in. Limits 0 for none. */
#define SC_NJ 16
typedef struct {
    int n;
    int (*inverse)(sc_vec const *p, double *q);
    void (*seed)(double *q);
    double vel[SC_NJ], acc[SC_NJ], jerk[SC_NJ];
} sc_kins;
/* for moves queued from now on */
void scSetKins(sc_kins const *k);
/* pieces the inverse failed on, which keep to the axis limits only */
unsigned scKinsFailures(void);

/* forget everything, at rest at pos */
void scReset(EmcPose const *pos);
void scSetAxisLimits(sc_axlim const *ax);
void scSetMaxFeedScale(double scale);
/* queue a move from the end of the last one; returns 0, or -1 if the
 * queue is full */
int scAddMove(sc_move_in const *in);
void scCycle(sc_cycle_in const *in, sc_cycle_out *out);
int scQueueFull(void);
int scDepth(void);
int scIsMoving(void);
/* the end of the last move queued, or where the motion is */
void scGoal(EmcPose *pos);
/* joint interpolated moves queued, the one under way included */
int scJointMoves(void);
/* run the path backwards over the moves done, or forwards again; only at
 * rest. Returns 0, or -1 while moving. */
int scSetReverse(int rev);

#endif
