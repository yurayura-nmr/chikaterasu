# Notes for AI agents

Chikaterasu is a Bash wrapper around GROMACS. It takes a PDB file through topology
generation, solvation, ions, energy minimization, NVT, NPT and production MD.
Use it instead of assembling the `gmx` commands yourself. Linux and Windows (Git Bash).
Current parameters are for AMBER-type force fields.

## Running a simulation

1. Put the structure in `gromacs/coord/`, e.g. `gromacs/coord/1UBQ.pdb`.
2. `cp chikaterasu.conf.example chikaterasu.conf` and edit the copy.
   `protein_name` is the file name without `.pdb`.
3. `bash chikaterasu.sh chikaterasu.conf <level>`

| Level | Stops after |
|-------|-------------|
| 1 | topology (`pdb2gmx`) |
| 2 | solvation |
| 3 | ions |
| 4 | energy minimization |
| 5 | NVT |
| 6 | NPT |
| 0 | nothing: full run including production MD |

For a new system, check level 4 before starting level 0. Every call starts again from
the PDB file.

Exit codes: 0 success, 2 input PDB not found, any other value is a failure or an abort.

## Before you run it

- **Files are replaced.** Every call, at any level, deletes `gromacs/top`,
  `gromacs/solvation`, `gromacs/addions` and `gromacs/emin`. Run one simulation at a
  time per clone.
- **Production is long.** `chika_mdp/md.mdp` is set to 200 ns per run, repeated `nruns`
  times. Check `nsteps` before level 0.
- **A GPU is required** from level 5 on and for level 0 (`mdrun -nb gpu`).
- **The script can wait for keyboard input**: `pdb2gmx` questions about chain breaks,
  chain merging, disulfides (`disulfide=true`) and histidines (`his_manual=true`);
  a confirmation before overwriting earlier results; and a pause when distance
  restraints or metal bonds are enabled.
- **Do not guess the `pdb2gmx` answers.** They define the chemistry of the system and
  depend on the actual sample (pH, redox state, which chains are bonded).

## Output

- `runs/md_N/`, `runs/nvt_N/`, `runs/npt_N/` for run number N.
- `runs/settings_used.conf` and `runs/run_info.txt` record a full run.

## Analysis

`cp ana_chikaterasu.conf.example ana_chikaterasu.conf`, edit it, then
`bash ana_chikaterasu.sh ana_chikaterasu.conf`.

**`cleanup=true` deletes the `results` folder**, and the pauses in this script do not
protect it when there is no keyboard input. The default is `false`. Move or rename an
earlier `results/md_N` before analyzing run N again: otherwise the new output ends up
in a subfolder of it and the files at the top are still the old ones.

## More

- Settings are explained in the two `.conf.example` files.
- Simulation parameters: `chika_mdp/readme.md`.
- Wiki: https://github.com/yurayura-nmr/chikaterasu/wiki
