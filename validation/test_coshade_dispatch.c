/* validation/test_coshade_dispatch.c -- layer 1b, no MPI.
   The bookkeeping of the collective evaluation:
   blocks of `block` rows go out from the head, the master claims single rows
   from the tail, the two never overlap, every row is evaluated exactly once,
   and the probe rows (the last n_given) are never handed out. */
#include <stdio.h>
#include <string.h>
#include "coshade_collective.h"

static int fails = 0;
#define CHECK(c, msg) do { if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)

static void scenario(int n0, int n_given, int block, int nworkers)
{
    coshade_plan p;
    int seen[4096] = {0};
    int first, count, row, i, rounds = 0;
    coshade_plan_init(&p, n0, n_given, block);
    CHECK(p.head == 0 && p.tail == n0 - n_given, "init: head 0, tail n0-n_given");
    while (!coshade_plan_done(&p) && rounds < 100000) {
        rounds++;
        /* every worker asks for a block, the master takes one row in between */
        for (i = 0; i < nworkers; ++i) {
            if (coshade_plan_next_block(&p, &first, &count)) {
                CHECK(count >= 1 && count <= block, "block size within [1, block]");
                CHECK(first + count <= p.tail, "block never crosses the tail");
                for (int r = first; r < first + count; ++r) seen[r]++;
                coshade_plan_mark(&p, first, count);
            }
        }
        if (coshade_plan_claim_tail(&p, &row)) {
            CHECK(row >= p.head, "tail row never below the head");
            seen[row]++;
            coshade_plan_mark(&p, row, 1);
        }
    }
    CHECK(coshade_plan_done(&p), "done reached");
    for (i = 0; i < n0 - n_given; ++i) CHECK(seen[i] == 1, "each row exactly once");
    for (i = n0 - n_given; i < n0; ++i) CHECK(seen[i] == 0, "probe rows never handed out");
    CHECK(!coshade_plan_next_block(&p, &first, &count), "no block after done");
    CHECK(!coshade_plan_claim_tail(&p, &row), "no tail row after done");
    CHECK(p.claimed == p.evaluated, "claimed equals evaluated");
    CHECK(p.evaluated == n0 - n_given, "evaluated equals n0 - n_given");
}

/* Interleaving next_block and claim_tail one call at a time (not one round
   per worker like scenario() above), so a head block can still be "in
   flight" (marked or not, it does not matter to the plan) while the tail
   is claimed twice in a row, and the following head block must stop
   exactly at the tail those claims left behind.
   n0 = 12, n_given = 0, block = 5:
     next_block  -> first=0, count=5   (rows 0..4),   head=5,  tail=12
     claim_tail  -> row=11                            head=5,  tail=11
     claim_tail  -> row=10                            head=5,  tail=10
     next_block  -> first=5, count=5   (rows 5..9),   head=10, tail=10
     claim_tail  -> none left: head has met the tail                     */
static void scenario_head_tail_overlap_guard(void)
{
    coshade_plan p;
    int first, count, row;

    coshade_plan_init(&p, 12, 0, 5);
    CHECK(p.head == 0 && p.tail == 12, "overlap guard: init head 0, tail 12");

    CHECK(coshade_plan_next_block(&p, &first, &count), "overlap guard: first block handed out");
    CHECK(first == 0 && count == 5, "overlap guard: first block is rows 0..4");
    coshade_plan_mark(&p, first, count);

    CHECK(coshade_plan_claim_tail(&p, &row), "overlap guard: first tail claim succeeds");
    CHECK(row == 11, "overlap guard: first tail claim is row 11");
    coshade_plan_mark(&p, row, 1);

    CHECK(coshade_plan_claim_tail(&p, &row), "overlap guard: second tail claim succeeds");
    CHECK(row == 10, "overlap guard: second tail claim is row 10");
    coshade_plan_mark(&p, row, 1);
    CHECK(p.tail == 10, "overlap guard: tail is 10 after two claims");

    CHECK(coshade_plan_next_block(&p, &first, &count), "overlap guard: second block handed out");
    CHECK(first == 5 && count == 5, "overlap guard: second block covers rows 5..9");
    CHECK(first + count <= p.tail, "overlap guard: second block never crosses the tail");
    coshade_plan_mark(&p, first, count);

    CHECK(p.head == p.tail, "overlap guard: head has met the tail at 10");
    CHECK(!coshade_plan_claim_tail(&p, &row), "overlap guard: no tail row left once head meets tail");
    CHECK(!coshade_plan_next_block(&p, &first, &count), "overlap guard: no head block left once head meets tail");
    CHECK(coshade_plan_done(&p), "overlap guard: done once every row is evaluated");
    CHECK(p.claimed == p.evaluated, "overlap guard: claimed equals evaluated");
    CHECK(p.evaluated == 12 - 0, "overlap guard: evaluated equals n0 - n_given");
}

/* MARK IS NOT WHEN THE BLOCK LEAVES. The master marks a block only when the
   worker's result comes back (coshadedispatchpoll_), so a block is out and
   unmarked while the master claims and marks single tail rows. done() must stay
   false until that block is marked -- it is what keeps the poll loop going --
   and the scenarios above never separate the two because they mark every block
   in the same breath as they hand it out.
   n0 = 7, n_given = 0, block = 5:
     next_block -> first=0, count=5  (rows 0..4)  head=5, tail=7   UNMARKED
     claim_tail -> row=6, mark                    head=5, tail=6
     claim_tail -> row=5, mark                    head=5, tail=5   head met tail
     done() == 0: 2 of 7 rows evaluated, the block is still in flight
     mark(0, 5)  -> 7 of 7 -> done() == 1                                    */
static void scenario_deferred_mark(void)
{
    coshade_plan p;
    int first, count, row;

    coshade_plan_init(&p, 7, 0, 5);
    CHECK(coshade_plan_next_block(&p, &first, &count), "deferred mark: block handed out");
    CHECK(first == 0 && count == 5, "deferred mark: the block is rows 0..4");
    CHECK(!coshade_plan_done(&p), "deferred mark: not done with the block still unmarked");

    CHECK(coshade_plan_claim_tail(&p, &row), "deferred mark: first tail claim succeeds");
    CHECK(row == 6, "deferred mark: first tail row is 6");
    coshade_plan_mark(&p, row, 1);
    CHECK(coshade_plan_claim_tail(&p, &row), "deferred mark: second tail claim succeeds");
    CHECK(row == 5, "deferred mark: second tail row is 5");
    coshade_plan_mark(&p, row, 1);

    CHECK(p.head == p.tail, "deferred mark: head has met the tail at 5");
    CHECK(p.evaluated == 2, "deferred mark: only the two tail rows are evaluated so far");
    CHECK(!coshade_plan_done(&p), "deferred mark: STILL not done, the block is unmarked");

    coshade_plan_mark(&p, first, count);
    CHECK(p.evaluated == 7, "deferred mark: seven rows evaluated once the block is marked");
    CHECK(coshade_plan_done(&p), "deferred mark: done once the block is marked");
    CHECK(p.claimed == p.evaluated, "deferred mark: claimed equals evaluated");
}

int main(void)
{
    scenario(180, 10, 10, 2);      /* nvar 10, 18*nvar, 2 workers */
    scenario(1800, 10, 10, 5);
    scenario(37, 10, 10, 1);       /* one worker, ragged last block */
    scenario(13, 10, 10, 3);       /* 3 rows to do, more workers than rows */
    scenario(10, 10, 10, 2);       /* nothing to do: done immediately */
    scenario(100, 0, 7, 4);        /* no probe rows, block 7 */
    scenario(11, 10, 10, 0);       /* no workers: the master claims every row from the tail */
    scenario_head_tail_overlap_guard();
    scenario_deferred_mark();
    if (fails) { printf("test_coshade_dispatch: FAILED %d\n", fails); return 1; }
    printf("test_coshade_dispatch: PASSED (0 failures)\n");
    return 0;
}
