"""Providers that drive a REAL benchmark through the CORE binary.

derivcheck/references.py holds the synthetic providers: closed-form problems
whose derivatives are written twice, once as the thing under test and once as
the analytic truth. They validate the harness.

This package holds the other kind. A provider here owns no mathematics at all;
it runs `bin/paralleltestbed_CORE --derivcheck-<family>` and reports what the
library handed back, so that the finite differences in derivcheck/finite_diff.py
are taken against the numbers a solver would actually receive. Nothing in here
may recompute a residual, a Jacobian or a gradient: a provider that knew how to
do that would be checking itself.
"""
