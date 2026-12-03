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
*   run is planned as one jerk limited profile from its start speed to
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

typedef struct {
    sc_geom geom;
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
    double vlimit_scale;    /* share of the max velocity slider, 0 for none */
    int sync;               /* TC_SYNC_NONE or TC_SYNC_VELOCITY */
    double uu_per_rev;
    syncdio_t syncdio;
} sc_move_in;

typedef struct {
    double dt;
    double feed_scale;      /* net feed scale */
    double vlimit;          /* the max velocity slider, 0 for none */
    int pausing;
    int aborting;
    double spindle_speed;   /* revolutions per second, for feed per revolution */
    int spindles_at_speed;
    void (*set_unlock)(int joint, int unlock);
    int (*is_unlocked)(int joint);
    void (*toggle_dio)(syncdio_t *dio);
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
} sc_cycle_out;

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

#endif
