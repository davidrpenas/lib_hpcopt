"""METHOD-SIDE STDOUT AND STDERR LINES -- the one table to edit when a method prints something new.

check_output_manifest.py accepts a stdout line when it comes out of a format of
the version's inventory (formats_<version>.tsv, generated from output.c and
never edited by hand) or when it matches one of the patterns below: the lines
that the methods, the dispatcher and the local solvers print themselves. A
branch that adds such a line adds ONE row here, with the file that prints it;
nothing in the checker's logic changes.

METHOD_STDERR is the same table for the lines the library prints on stderr
outside output.c: today the sampling space's and the box checker's (natural
coordinates, 2026-10) -- the log-scale fallback warning that rank 0 prints once,
and ERROR[61] and ERROR[60], each with the line that names the variable -- and
the log variant's setup refusals, ERROR[66] and ERROR[67] with the line that
names the cause (<log_search>, 2026-10-20), and ERROR[68] of HPCOPT_SHADE_NP0
with the line that quotes the value. No run
is held to it: check_output_manifest.py reads stdout and the files, and a run's
stderr also carries what the MPI runtime prints. It is held to the sources
instead: test_output_manifest.py renders every one of these messages from the
format strings it reads out of the C files and requires each line to match a
row, so a reworded message fails there rather than leaving a stale row.
"""

# (regular expression for the whole line, the source that prints it)
METHOD_STDOUT = [
    (r"^ ?$",
     "blank separators: the Fortran banners (common_functions.f90) and output.c"),
    (r"^\*{12} (OPTIMIZATION BEGINS|RESULTS) \*+$",
     "common_functions.f90"),
    (r"^ID SLAVE: +\d+ +Refset size: +\d+ +ndiverse: +\d+$",
     "common_functions.f90"),
    (r"^ID +\d+ +-- SEED RANDOM NUMBERS: +-?\d+(\.\d+)?$",
     "common_functions.f90"),
    (r"^SERIAL SEED -?\d+(\.\d+)?$",
     "method_module/common_solver_operations.c"),
    (r"^ *\[PROGRAM FINISHED\] .*$",
     "common_functions.f90 (the closing banner, fc96000; right-justified by its A-format)"),
    (r"^ +Call to local solver\. Input Fx:(?: *-?(?:\d+\.\d{10}|NaN|Infinity)|\*{25})$",
     "localsolvers/localsolver.f90 (A33,F25.10: 25 asterisks when Fx overflows the field)"),
    (r"^ +Stop local solver\. Output Fx:(?: *-?(?:\d+\.\d{10}|NaN|Infinity)|\*{25})$",
     "localsolvers/localsolver.f90 (A31,F25.10: 25 asterisks when Fx overflows the field)"),
    (r"^ Iterations: .*$",
     "scattersearch.f90, acessdist.f90, shade.f90, essm.f90"),
    (r"^ Initial Pop: .*$",
     "hyper.f90, coshade.f90, cess.f90, scattersearch.f90"),
    (r"^ Refset size automatically calculated: .*$",
     "scattersearchfunctions.f90"),
    (r"^ Number of diverse solutions automatically calculated:: .*$",
     "scattersearchfunctions.f90"),
    (r"^[\[(]SLAVE ID= *\d+\] (Final local refinement with|Initial point function value"
     r"|Local solution function value) *: .*$",
     "scattersearchfunctions.f90, localsolvers/localsolver.f90"),
    (r"^ LPSR: population reduced from \d+ to \d+$",
     "shade.f90, coshade.f90"),
    (r"^Local solver: .*$",
     "parallelscattersearchfunctions.f90, shade.f90, coshade.f90"),
    (r"^Roulette: ran=.*$",
     "shade.f90, coshade.f90"),
    (r"^Collective init: .*$",
     "coshade.f90"),
    (r"^COSHADE master: .*$",
     "coshade_cooperation.f90"),
    (r"^__modcoshade_MOD_coshade$",
     "method_module/solversinterface.c:301 (a debug print of the dispatcher, once per rank)"),
    (r"^\[PROCESSOR ID= *\d+\] .*$",
     "hyper.f90, coshade.f90, cess.f90, acessdist.f90"),
    (r"^local search skipped: run time budget spent \(remaining -?\d+\.\d{2} s\)$",
     "method_module/localsolvers.c:860 (the budget guard of the local search)"),
    (r"^(NOTE|WARNING): .*$",
     "coshade.f90, coshade_cooperation.f90, shade.f90, localsolvers/localsolver.f90, "
     "method_module/localsolvers.c, method_module/shade_np0.c"),
    (r"^\* LOG SEARCH ENABLED: <log_search> 1: (?:ScatterSearch|shade) searches the sampling space "
     r"\(\d+ variable\(s\) as log\(x \+ shift\), \d+ linearly\); the objective and every output get "
     r"natural x$",
     "method_module/sampling_space.c (hpcopt_setup_sampling_space: the log variant, rank 0, once per process)"),
    (r"^NP0 = \d+ \(HPCOPT_SHADE_NP0\)$",
     "shade.f90 (HPCOPT_SHADE_NP0, experimental: the initial population from the environment)"),
]

# a double as %g, %.6g or %.17g print it, the non-finite spellings included
_G = r"-?(?:inf|nan|\d+(?:\.\d+)?(?:e[+-]\d{2,})?)"
_XBOX = r"x\[\d+\] in \[" + _G + ", " + _G + r"\]"

# (regular expression for the whole line, the source that prints it)
METHOD_STDERR = [
    (r"^$",
     "error/def_errors.h (every ERROR[nn] message opens with a newline)"),
    (r"^WARNING: log_scale: \d+ variable\(s\) cannot be sampled in log scale \(their log box is "
     r"empty, inverted or not finite\) and are drawn linearly in \[lb, ub\]: " + _XBOX
     + r"(?:, " + _XBOX + r"){0,4}(?:; and \d+ more)?$",
     "method_module/sampling_space.c (hpcopt_sampling_fallback_message, printed once per process "
     "by hpcopt_setup_sampling_space on rank 0; at most five variables are named)"),
    (r"^\*\tERROR\[61\]: the sampling space of the problem cannot be built, or is missing or of "
     r"the wrong size\.$",
     "error/def_errors.h error61, printed by method_module/sampling_space.c (sampling_fatal)"),
    (r"^\*\t(?:\d+ variable\(s\) have a bound that is not finite, and no point can be drawn in "
     r"such a box: first " + _XBOX + r"\. Give every variable a finite <lb> and <ub>\."
     r"|hpcopt_sampling_(?:box|to_method|output_point): the sampling space is (?:missing|of another size) "
     r"\(-?\d+ variables asked, -?\d+ built\); hpcopt_setup_sampling_space must run before any "
     r"point is generated"
     r"|hpcopt_setup_sampling_space was handed no experiment"
     r"|out of memory while building the sampling space"
     r"|the sampling space could not be built \(no bounds, or no memory\))$",
     "method_module/sampling_space.c (sampling_fatal: the line after ERROR[61]) and "
     "method_module/sampling_space.h (hpcopt_sampling_output_point, inline)"),
    (r"^\*\tERROR\[60\]: HPCOPT_CHECK_BOX: a point outside the problem box was generated, or "
     r"reached the objective or a local solver\.$",
     "error/def_errors.h error60, printed by method_module/evaluationinterface.c (hpcopt_check_box) "
     "and method_module/sampling_space.c (sampling_check_mapped)"),
    (r"^\*\tHPCOPT_CHECK_BOX: method .+, site .+, rank -?\d+: \d+ of \d+ variable\(s\) outside "
     r"the box(?: beyond the map's rounding)?; first x\[\d+\] = " + _G + r", box \[" + _G + ", "
     + _G + r"\]$",
     "method_module/evaluationinterface.c (hpcopt_check_box), method_module/sampling_space.c "
     "(sampling_check_point): the line after ERROR[60]"),
    (r"^\*\tERROR\[66\]: <log_search> 1 cannot run this configuration\.$",
     "error/def_errors.h error66, printed by method_module/sampling_space.c (log_search_refuse)"),
    (r"^\*\tERROR\[67\]: <log_search> 1 cannot run this local solver\.$",
     "error/def_errors.h error67, printed by method_module/sampling_space.c (log_search_refuse)"),
    (r"^\*\tlog_search: <log_search> 1 (?:"
     r"is for the methods ScatterSearch and shade, which search the sampling space themselves; this input "
     r"runs \S+"
     r"|needs <log_scale> 1: with <log_scale> -?\d+ the sampling space is the natural box and nothing would "
     r"be searched in log"
     r"|cannot search the integer and binary variables of this problem \(<int_var> -?\d+, <bin_var> -?\d+\): "
     r"they are rounded in the method's coordinates, and a rounded log\(x \+ shift\) is not an integer x"
     # the solvers the log variant runs, as sampling_space.c names them from its own list ("a", "a and b",
     # "a, b and c"): the list grows (fides, misqp, cmaes and the five NLopt solvers, 2026-10-21) and the row
     # is about the line's shape, not the list; NLopt's names have capitals
     r"|runs the local search in the method's coordinates, which only [A-Za-z0-9.]+(?:, [A-Za-z0-9.]+)*"
     r"(?: and [A-Za-z0-9.]+)? do; <(?:solver|finish|local_solvers)> says \S+)$",
     "method_module/sampling_space.c (hpcopt_log_search_refusal, log_search_refuse: the line after "
     "ERROR[66]/[67])"),
    (r"^\*\tERROR\[68\]: HPCOPT_SHADE_NP0 is not a valid initial population for shade\.$",
     "error/def_errors.h error68, printed by method_module/shade_np0.c (hpcopt_shade_np0_refresh)"),
    (r'^\*\tHPCOPT_SHADE_NP0=".{0,40}": the initial population of shade must be a decimal integer from '
     r'\d+ to \d+\.$',
     "method_module/shade_np0.c (hpcopt_shade_np0_refresh): the line after ERROR[68]"),
]


def patterns():
    """The regular expressions alone, as rules.stdout_matcher takes them."""
    return [rx for rx, _src in METHOD_STDOUT]


def stderr_patterns():
    """The stderr table's regular expressions alone."""
    return [rx for rx, _src in METHOD_STDERR]
