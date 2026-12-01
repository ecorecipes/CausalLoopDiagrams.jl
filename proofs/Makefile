.PHONY: build core theory audit audit-core audit-theory shadows mathlib-free roadmap clean

LIB := CausalLoopDiagramsProofs

# Every module of the Mathlib-free core. `Theory/` is deliberately absent: ADR 0028 confines
# the Mathlib dependency to that one library, and `make mathlib-free` checks the confinement.
CORE := $(LIB).lean Audit.lean $(filter-out $(LIB)/Theory.lean,$(wildcard $(LIB)/*.lean))

# Both libraries. Each must be sorry-free and warning-free.
build: core theory

# The default target: the polarity rig, Mathlib-free. A clean build takes seconds.
core:
	lake build --wfail

# The composition theorem, against Mathlib (ADR 0028). The first build after a cold start
# spends minutes reading ~5 GB of Mathlib oleans; that is I/O, not elaboration, and a second
# build of the same files takes seconds.
theory:
	lake build --wfail Theory

# Fail-closed axiom audit for both the Mathlib-free core and the Theory library.
audit: audit-core audit-theory

# Print and check the axioms every headline theorem of the core uses.
audit-core:
	@mkdir -p .lake
	@lake env lean Audit.lean > .lake/audit.log 2>&1 || { cat .lake/audit.log; exit 1; }
	@cat .lake/audit.log
	python3 scripts/audit.py .lake/audit.log --file Audit.lean

# The same for the composition theorem, which inherits Mathlib's three standard axioms --
# the price of the real numbers, and the reason the two audits are separate files.
audit-theory:
	@mkdir -p .lake
	@lake env lean AuditTheory.lean > .lake/audit-theory.log 2>&1 || { cat .lake/audit-theory.log; exit 1; }
	@cat .lake/audit-theory.log
	python3 scripts/audit.py .lake/audit-theory.log --file AuditTheory.lean

# ShadowBench SA-PASS semantic-alignment shadows (arXiv:2608.29270v1).
shadows:
	lake build Shadows --wfail
	python3 scripts/check_shadows.py

# ADR 0028's separation: nothing the default target builds may reach Mathlib, either
# directly or through `Theory`.
mathlib-free:
	@if grep -lE '^import (Mathlib|$(LIB)\.Theory)' $(CORE); then \
	  echo "ERROR: a core module reaches Mathlib; ADR 0028 confines it to Theory/"; exit 1; \
	else echo "OK: the default target reaches no Mathlib (ADR 0028)"; fi

# The remaining-work module. It contains documentation and no declarations, so this only
# checks that the file still elaborates.
roadmap:
	lake build $(LIB).Roadmap

clean:
	lake clean
