# Submissions

One folder per entry:

    submissions/<model>/<instance>/<YYYY-MM-DD>_<team>_<method>/
        metadata.yaml   from template/metadata.yaml
        README.md       from template/README.md
        log.txt         the output of your own measurement and of op_verify.py logpsi-check (or any *.log)

`<model>/<instance>` is the instance id of any instance in QMBL (listed on qmbl.org/instances/);
an open problem is one with no exact energy. For example,
`submissions/J1J2/square_100_P_0.5/2026-10-08_example-lab_vit/`. Folder names are lower case with
words joined by hyphens. Checkpoints and samples do not go here: link them from `metadata.yaml`
(no file over 5 MB).

### Finite deterministic format (draft only)

RULES.md §8.3 allows the lowest eigenvalue in a stated finite subspace as a deterministic
variational entry. The separate `template/deterministic.metadata.yaml` describes the future
entry format; the energy is an exact quoted decimal string, a log and compute block are optional, no checkpoint or logpsi is needed.
Format recognition is not evaluation: these entries cannot yet be published or scored.
Wait for the separately reviewed deterministic evaluator before submitting a measured entry.
