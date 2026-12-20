## Veryl projects and external controllers

Use [VerylProject::open] to select a project or [VerylProject::discover] to
search enclosing directories. [VerylProject::compilation_plan] indexes
module declarations. [VerylCompilationPlan::elaborate] checks the pin order
and returns a [VerylRunnerContract] for the selected adapter.

The frontend leaves module bodies in the original sources. To execute a
controller, use `zams cosim --veryl FILE --digital-bin PATH` with an
external runner that implements the Zams OPEN/DRIVE protocol.
