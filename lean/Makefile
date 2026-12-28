.PHONY: formal
formal:
	lake build Universality
	lake env lean -DwarningAsError=true Audit.lean
