# Stored outputs in which a local directory prefix was replaced

Some stored outputs contained the absolute path of the directory in which they were produced: in a line printed by
the shell's `time` (the interpreter path in front of the command), in a `SyntaxWarning` line or a traceback printed
by the interpreter (the path of the script), or in the `command` field of a job record. In the copies shipped here
the directory prefix is replaced by the token `<root>`; nothing else is changed (same number of lines, every other
byte identical). Two prefixes were replaced, both by `<root>`: the working directory of the computations (in front
of the sub-directory of the script) and the directory that holds the interpreter environment (in front of
`.venv/bin/python`). The originals are not part of the package; their sha256 is given so that a holder of the
original files can verify the correspondence (`tools/check_records_closure.py` applies the same substitution and
compares). The changed lines are timing lines, warning lines, traceback lines and one command field; none of them carries a
number that is compared by `check_outputs.py`.

| cleaned file (path in the package) | sha256 of the original | sha256 of the cleaned copy | lines changed |
|---|---|---|---|
| `expected/dim3_table/main/c1_q4.log` | `e373911422ec41c66f6592227e8e18e43b824ad82ef65f753b0c32855d88d4b8` | `4193e7a615c32941af150521fbf649c5f34ef72fbe8561f941e45070346df5a5` | 1 |
| `expected/f32/main/c4_small.log` | `a6ea36fdf81511b203a6afe2027823dc45d97d59d5b012c01c33752521c3d113` | `9d89a31bd80e8a55640f3e14e6c7d64f6bf26ce4b00d55cd2e797711852cf9fe` | 1 |
| `expected/f32/reimpl_b/ghost_q2.log` | `c1d6cb0313c8fc26196b76aeb4e9243aa24f8f7e665cc218f63970a2839e367a` | `5c4792beb2628700514c2bacbbf7c74c3efbe062f957db55ad05ef6f561830c6` | 1 |
| `expected/thmA_cells/reimpl_b/s2_highk.log` | `56654c8420f4c6ec56252625067e292bd0c327be9c703b1e5fbf97c0ac763a78` | `0815e7d532ef6e581bb514afc4fc1f2e95d97caada66aa0fb3f2ff8357bfcf28` | 1 |
| `expected/thmA_cells/reimpl_b/s2_highk_part1.log` | `56654c8420f4c6ec56252625067e292bd0c327be9c703b1e5fbf97c0ac763a78` | `0815e7d532ef6e581bb514afc4fc1f2e95d97caada66aa0fb3f2ff8357bfcf28` | 1 |
| `supplementary_checks/expected/code/a1_cor610.log` | `091dbb33c6f3f7c6f86cc5423ed84b700b773d3a0839c4b313e3c061fdf19d34` | `0dacd4326173c428e89985eb25e10e5484338a0ab5b9508d0da8276c0cabcf8e` | 1 |
| `supplementary_checks/expected/code/a1_cor610_full.log` | `7562cde84e0f4dd4c690f5659a22988015d2a337c14fdd472f5f9e930a7a55a7` | `bbaa3826f71a79fe8edeb2270163c0472d208dec6863afad0cd34a1471f96e9c` | 1 |
| `supplementary_checks/expected/code/g2_g3_f4.log` | `fcf89130be38eb3b34dd9710bcb16e9767dec80ef65ad0be02a5e0563ccea12b` | `5551b162abbe97ce292d36e75176f694f291ea38af197b85387894c6f786b180` | 1 |
| `supplementary_checks/expected/code/lrs_dual.log` | `b7ccfd32af0070fb3b1f5d5ecf120fb1f9413dfc0dc5809dac1afedcbf81eb0e` | `ca7b7b82822bc5d5a70d333fd5e96696d4fbdd03aab9925503bb73c282e0da8a` | 1 |
| `supplementary_checks/expected/code/lrs_s_classes.log` | `51d28b85471cad6699054a653e7ce577e33647e821c4410f8738a295c82614ae` | `7b32aaca1dec9f490325ce9dbac7c6c502d94c86c69c58592a748d9f98253b16` | 1 |
| `supplementary_checks/expected/code/twisted.log` | `c49406a4c90b91ec42a4c0b04ace0f727ea76a8c9489541dac2614c5fc651630` | `2386342910dd01cae56120caa0e9582df181ae70188217857e29cfdd40625ba4` | 1 |
| `supplementary_checks/expected/code/u1_w.log` | `f86ff926dbdb435b30c94ad00dfa5fd0d9ae541d332d192f56b21f0610daca6b` | `6a37d47707f19c8a2619541fc816e203b5affab9651d29ec864fab91e832875b` | 1 |
| `supplementary_checks/expected/code2/lprime_reduced.log` | `7227fffaa18319fb22d2b15999cb8589bdc96f37623610a7c8b07901cce34c1c` | `7fbf4206d2750ddc6686c747967e881b9d920fb056a6db40ec754394a40dc044` | 2 |

## Job records

The six job records of the m = 2 search (`expected/m2_search/sentinels/`) carried a project label in their file name
and in their `id` field. The label is replaced by `job` in both places (`<label>_q7.DONE.json` → `job_q7.DONE.json`,
`"id": "<label>_q7"` → `"id": "job_q7"`); in `job_q5C.DONE.json` the directory prefix in the `command` field is
replaced as above. Nothing else is changed.

| cleaned file (path in the package) | sha256 of the original | sha256 of the cleaned copy | lines changed |
|---|---|---|---|
| `expected/m2_search/sentinels/job_q11.DONE.json` | `1f8b7ad11fbe3b33c1e4f2c09211231f8ab21589ad6ff61097e6d68b6f71bd08` | `6f928aeadaee97197ee8c3758a34ee2419dc8050a0e42c2106a4478846ded59d` | 1 |
| `expected/m2_search/sentinels/job_q5.DONE.json` | `6200f6c70283581d4c20d7fdd48058d1259f73338a097d33b82f666b973417e7` | `3363e79548f355c05d97e55ca222b84461c7c7e336b41af5214ce92be10057b8` | 1 |
| `expected/m2_search/sentinels/job_q5C.DONE.json` | `c3c11717a73bee11efc87be7250f2f5c8566b642708169208de244f8a7ed0fd8` | `bc59438bb5bb6cebe7b3f392a3a8ffb11290f9ef8fc7f82a04be990dc878200a` | 2 |
| `expected/m2_search/sentinels/job_q7.DONE.json` | `2210a6f3fe9aaa072e27b771be2afe19d387044705298ea7133ec223cba20a21` | `7488e0e8c39c09df72f75b1b155a82bebd78c8e498e4e8c026ed54096e21e16b` | 1 |
| `expected/m2_search/sentinels/job_q8.DONE.json` | `ceb5900bf8b4d29d7d8a25f77bd4b7d95ed1bbb68c41695f29a0db0b399373bb` | `bbe5fc30eb03612a9dc238ac7cb98718aab8b650028528be7b52a751aaa9fa37` | 1 |
| `expected/m2_search/sentinels/job_q9.DONE.json` | `a43793b2d5d23ec65a2dd25309d99be36ebf2dd74e150d44b1306ffedd6ec627` | `a816cf562f3eb8e890492f2a530827ecfab5044c2fdd3c9f101086d54ea2d015` | 1 |
