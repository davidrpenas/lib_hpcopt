#include <structure_paralleltestbed.h>

/*
 * The MINLP example inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml declares:
 * four variables of which the last three are integer, three inequality
 * constraints bounded above by (8, 10, 5) and below by -infinity, the box
 * [0,10]^4, the starting point (3,4,5,1) and the declared optimum -40.9575.
 * Those numbers are the mixed-integer example of the SSm/eSS toolbox this
 * library descends from:
 *
 *   min  f(x) = x2^2 + x3^2 + 2*x1^2 + x4^2 - 5*x2 - 5*x3 - 21*x1 + 7*x4
 *   s.t. g1(x) = x2^2 + x3^2 + x1^2 + x4^2 + x2 - x3 + x1 - x4  <=  8
 *        g2(x) = x2^2 + 2*x3^2 + x1^2 + 2*x4^2 - x2 - x4        <= 10
 *        g3(x) = 2*x2^2 + x3^2 + x1^2 + 2*x2 - x3 - x4          <=  5
 *        0 <= x <= 10,  x2, x3, x4 integer
 *
 * whose solution is f* = -40.9575 at x* = (sqrt(5), 0, 1, 0), with g3 active.
 *
 * It was not in the tree. `typebench customized` dispatched EVERY input to
 * examplefunction (example.c), which is a different, continuous problem of
 * dimension 6: its objective is -x(4) and its constraints read x(5) and x(6),
 * two coordinates past the end of a four-variable point. So the MINLP template
 * was maximising the fourth variable against the box, whose optimum inside
 * [0,10] is exactly -10 -- the value the phase-2 smoke of task 2.8 reported as
 * misqp's best after 22 911 local searches -- while its constraints were
 * uninitialised heap. <id> selects between the two now (0 = example.c, the
 * previous behaviour for every existing input; 1 = this one).
 *
 * The integer coordinates arrive already rounded from the eSS (ssm_evalfc ->
 * ssm_round_int) and integral from MISQP, which keeps its integer iterates on
 * the grid; f and g are defined for any real point regardless, so a caller
 * that does not round gets the continuous relaxation rather than nonsense.
 *
 * g is the RAW constraint vector: the eSS compares it against <cl>/<cu> itself
 * (ssm_penalty_function) and the misqp interface maps it into MISQP's rows
 * (misqp_constraint_map). Nothing here knows about the bounds.
 */
void* examplefunctionminlp(double *x, void *data) {
    experiment_total *exp1;
    output_function *res;
    double *g;

    exp1 = (experiment_total *) data;
    (void) exp1;

    res = (output_function *) calloc(1, sizeof(output_function));
    g = (double *) calloc(3, sizeof(double));

    res->value = x[1]*x[1] + x[2]*x[2] + 2.0*x[0]*x[0] + x[3]*x[3]
                 - 5.0*x[1] - 5.0*x[2] - 21.0*x[0] + 7.0*x[3];

    g[0] = x[1]*x[1] + x[2]*x[2] + x[0]*x[0] + x[3]*x[3] + x[1] - x[2] + x[0] - x[3];
    g[1] = x[1]*x[1] + 2.0*x[2]*x[2] + x[0]*x[0] + 2.0*x[3]*x[3] - x[1] - x[3];
    g[2] = 2.0*x[1]*x[1] + x[2]*x[2] + x[0]*x[0] + 2.0*x[1] - x[2] - x[3];

    res->g = g;

    return res;
}
