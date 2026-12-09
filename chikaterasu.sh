#!/bin/bash

: '
*************************************************************
Chikaterasu         Version: dev
gmx                 Version: 2025.3, 2026.3 (Linux and Windows)

For recent changes or issues, please refer to the GitHub repository.
Windows: runs under Git Bash (no WSL needed). Setup notes:
https://github.com/yurayura-nmr/chikaterasu/wiki/Running-Chikaterasu-on-Windows-(native-GROMACS---Git-Bash)

Author: Erik Walinda
Affiliation: Kyoto University, Graduate School of Medicine
*************************************************************
'

: '
*************************************************************
Usage: bash chikaterasu.sh <conf_file> [debug_level]
Settings for a run are in a conf file: copy chikaterasu.conf.example
and edit your copy. Most other parameters are in .mdp files in chika_mdp/.
The starting PDB file must be placed in the gromacs/coord directory.

Debug Level Options:
0   Full production MD run (NPT); no debug output
1   Topology generation (pdb2gmx)
2   Solvation step
3   Addition of counterions and distance restraints
4   Energy minimization
5   NVT equilibration completed
6   NPT equilibration completed
*************************************************************
'

# === Settings ===
# All settings live in a conf file (see chikaterasu.conf.example).
usage() {
    cat <<'USAGE'
Usage: bash chikaterasu.sh <conf_file> [debug_level]

  conf_file    Settings file for this run. Create one with:
                   cp chikaterasu.conf.example chikaterasu.conf
  debug_level  Optional, 0-6 (0 = full run). Overrides debug_level in the
               conf file. See the list at the top of this script.

Example: bash chikaterasu.sh chikaterasu.conf 1
USAGE
}

case "$1" in
    -h|--help) usage; exit 0 ;;
esac

if [ -z "$1" ]; then
    echo "[Chikaterasu] ERROR: no conf file given." >&2
    usage >&2
    exit 1
fi
if [ ! -f "$1" ]; then
    echo "[Chikaterasu] ERROR: conf file '$1' not found." >&2
    echo "[Chikaterasu] The first argument is the conf file, the second is the debug level." >&2
    usage >&2
    exit 1
fi
# Absolute path, because the script changes directory below
conf_file="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
# tr: tolerate Windows line endings from editors such as Notepad
source <(tr -d '\015' < "$conf_file")

required_settings="protein_name nruns his_manual enable_disres enable_metal_bonds disulfide forcefield
specify_salt_concentration salt_concentration pos_ions neg_ions magnesium
insert_small_molecules insert_small_molecules_number protein_with_small_molecules
protein_added_small_molecule_name amber box_manual box_empty box_dim cell_shape water"
missing_settings=""
for key in $required_settings; do
    if [ -z "${!key+x}" ]; then
        missing_settings="$missing_settings $key"
    fi
done
if [ -n "$missing_settings" ]; then
    echo "[Chikaterasu] ERROR: '$conf_file' does not define:$missing_settings" >&2
    echo "[Chikaterasu] Compare it with chikaterasu.conf.example." >&2
    exit 1
fi

if [ -n "$2" ]; then
    debug_level=$2
fi
debug_level=${debug_level:-0}
case "$debug_level" in
    [0-6]) ;;
    *)
        echo "[Chikaterasu] ERROR: debug_level must be 0-6, got '$debug_level'." >&2
        usage >&2
        exit 1
        ;;
esac
echo "[Chikaterasu] Settings from $conf_file. Debug level $debug_level."

: '
*************************************************************
Setting up directories for the run.
*************************************************************
'

# Stop at the first failed command, so later steps never run on stale files
set -eEo pipefail
trap 'echo "[Chikaterasu] ERROR: a command failed at line $LINENO. Stopping; see the messages above."' ERR

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
# All paths below are relative to the repository folder
cd "$SCRIPT_DIR" || exit 1

# === Derive water_file from water model ===
case "$water" in
    tip4p)  water_file="tip4p.gro" ;;
    tip5p)  water_file="tip5p.gro" ;;
    *)      water_file=""         ;;   # tip3p, spc, spce, none → use gmx default
esac

if [ -d "./runs" ]; then
    echo "[Chikaterasu] Note: './runs' already exists from an earlier run in this folder."
else
    echo "[Chikaterasu] No existing './runs' directory found. Starting a fresh run."
fi

: '
*************************************************************
Protect earlier results
A full run moves its output into runs/{nvt,npt,md}_N and
would overwrite same-named files from a previous run.
Levels 1-6 exit before that, so they are not checked.
*************************************************************
'
case "$debug_level" in
    [1-6]) ;;
    *)
        existing=""
        for i in $(seq 1 $nruns); do
            for dir in runs/nvt_$i runs/npt_$i runs/md_$i; do
                if [ -d "$dir" ] && [ -n "$(ls -A "$dir")" ]; then
                    existing="$existing $dir"
                fi
            done
        done

        if [ -n "$existing" ]; then
            echo "[Chikaterasu] These folders already contain results:"
            printf '    %s\n' $existing
            answer=""
            read -r -p "[Chikaterasu] Their files will be OVERWRITTEN. Continue? [y/N] " answer || true
            case "$answer" in
                [yY]) ;;
                *) echo "[Chikaterasu] Aborted. Nothing was changed."; exit 1 ;;
            esac
        fi
        ;;
esac

mkdir -p gromacs
rm -rf gromacs/top
rm -rf gromacs/solvation
rm -rf gromacs/addions
rm -rf gromacs/emin
mkdir -p gromacs/top
mkdir -p gromacs/solvation
mkdir -p gromacs/addions
mkdir -p gromacs/emin
mkdir -p gromacs/coord
mkdir -p runs
mkdir -p runs/nvt
mkdir -p runs/npt
mkdir -p runs/md
mkdir -p custom_analysis

# === Record the settings of this run ===
# Full runs only, so that test levels 1-6 do not overwrite the record.
if [ "$debug_level" = 0 ] ; then
    cp "$conf_file" runs/settings_used.conf
    gmx_version_line=$(gmx --version 2>/dev/null | grep -m1 "GROMACS version" || true)
    chika_commit=$(git -C "$SCRIPT_DIR" rev-parse --short HEAD 2>/dev/null || echo "unknown")
    if [ "$chika_commit" != "unknown" ] && ! git -C "$SCRIPT_DIR" diff --quiet HEAD 2>/dev/null ; then
        chika_commit="$chika_commit (script has uncommitted changes)"
    fi
    {
        echo "Date:         $(date '+%Y-%m-%d %H:%M:%S')"
        echo "Chikaterasu:  $chika_commit"
        echo "GROMACS:      ${gmx_version_line:-unknown}"
        echo "Conf file:    $conf_file (copied to runs/settings_used.conf)"
    } > runs/run_info.txt
    echo "[Chikaterasu] Saved the settings of this run to runs/settings_used.conf and runs/run_info.txt."
fi

: '
*************************************************************
[pdb2gmx]
Generate topology and position restraints
*************************************************************
'

cd gromacs/coord

# Check if user-defined file exists. Exit if file not found.
if [ ! -e $protein_name.pdb ]; then
    echo "[Chikaterasu] PDB input file does not exist in ./gromacs/coord/ folder. Exiting!"
    exit 2
  else
    echo "[Chikaterasu] Found PDB input file. Will now convert to gromacs format."
fi

# === Windows (Git Bash) ===
# Native gmx.exe does not see the Git Bash window as a terminal, so the
# interactive pdb2gmx prompts stay hidden and the run appears to hang.
# winpty fixes this. It needs a real terminal, so it is not used for
# piped input. Linux is unaffected.
GMX_TTY=""
case "$(uname -s)" in
    MINGW*|MSYS*)
        if [ -t 0 ] && [ -t 1 ] && command -v winpty >/dev/null 2>&1 ; then
            GMX_TTY="winpty"
        fi
        ;;
esac

if [ "$insert_small_molecules" = false ] ; then

    # === Build the base command ===
    # An empty forcefield leaves the choice to pdb2gmx (interactive)
    ff_option=""
    if [ -n "$forcefield" ] ; then
        ff_option="-ff $forcefield"
    fi
    PDB2GMX_BASE="$GMX_TTY gmx pdb2gmx -f $protein_name.pdb -o ../top/$protein_name.pdb_processed.gro -p ../top/topol.top -water $water $ff_option -ignh"

    # Explain the pdb2gmx questions, which are hard to understand on their own
    cat <<'EOF'

[Chikaterasu] ---------------- READ BEFORE ANSWERING ----------------
GROMACS may now ask you some questions (type y or n, then Enter).

"Split the chain ... between residue X and Y?"
    y = X and Y are NOT connected (two different molecules, or
        protein next to water or ions).
    n = they are neighbours in the same polypeptide or nucleic acid.

"Merge chain ... and chain ... into a single moleculetype?"
    y = the two chains are bonded to each other, e.g. by a disulfide
        (insulin chains A and B), or you will add bonds or distance
        restraints between them.
    n = otherwise.
EOF
    if [ "$disulfide" = true ] && [ "$his_manual" != true ] ; then
        cat <<'EOF'

"Link CYS-.. SG-.. and CYS-.. SG-.. (y/n)?"
    y = this disulfide bond exists in your sample.
    n = these cysteines are reduced (check your NMR sample conditions).
EOF
    fi
    if [ "$his_manual" = true ] ; then
        cat <<'EOF'

Histidine protonation: choose the state for each histidine that fits
the pH of your sample. If unsure, check before you continue.
EOF
    fi
    echo "[Chikaterasu] If unsure about any answer, stop with CTRL+C and check first."
    echo
    if [ -t 0 ] ; then
        read -r -p "[Chikaterasu] Press Enter to continue. " dummy
    fi

    if [ "$his_manual" = true ] ; then
        #eval "$PDB2GMX_BASE -chainsep interactive -rtpres -merge interactive -his"
        eval "$PDB2GMX_BASE -chainsep interactive -merge interactive -his"
    elif [ "$disulfide" = true ] ; then
        #eval "$PDB2GMX_BASE -rtpres -ss"
        eval "$PDB2GMX_BASE -chainsep interactive -merge interactive -ss"
    elif [ "$amber" = true ] ; then
        #eval "$PDB2GMX_BASE -chainsep interactive -rtpres -merge interactive"
        eval "$PDB2GMX_BASE -chainsep interactive -merge interactive"
    else
        #eval "$PDB2GMX_BASE -chainsep interactive -rtpres -merge interactive -ter"
        eval "$PDB2GMX_BASE -chainsep interactive -merge interactive -ter"
    fi

fi

# Case b: only small molecule simulation, no protein
# insert_small_molecules=true

if [ "$insert_small_molecules" = true ] ; then
    if [ "$protein_with_small_molecules" = false ]; then
        echo "" > empty.pdb
        gmx insert-molecules -f empty.pdb -ci $protein_name.pdb -o teibunshibox.pdb -nmol $insert_small_molecules_number -box $box_dim
        $GMX_TTY gmx pdb2gmx -f teibunshibox.pdb -o ../top/$protein_name.pdb_processed.gro -p ../top/topol.top -water $water -chainsep interactive -ignh -rtpres -merge interactive
    fi

    # New: Case c: small molecule and protein. Add molecule to a copy for the initial protein file.
    if [ "$protein_with_small_molecules" = true ]; then
        gmx insert-molecules -f $protein_name.pdb -ci $protein_added_small_molecule_name.pdb -o protein_with_added_molecules.pdb -nmol $insert_small_molecules_number -box $box_dim
        $GMX_TTY gmx pdb2gmx -f protein_with_added_molecules.pdb -o ../top/$protein_name.pdb_processed.gro -p ../top/topol.top -water $water -chainsep interactive -ignh -rtpres -merge interactive
    fi
fi

mv *.itp ../top/
rm -f \#*
rm -f ../top/\#*

cd ../..

if [ "$debug_level" = 1 ] ; then
    echo "[Chikaterasu] Debug level 1 set. Exiting after initial topology generation [pdb2gmx]"
    exit 0
fi


: '
*************************************************************
Solvate the protein 
If defined set the box dimensions manually

Gromacs will print a warning starting with:
[WARNING: Masses and atomic (Van der Waals) radii will be guessed ...]
... but that is fine.
See: https://www.researchgate.net/post/MD-simulation-using-gromacs-using-the-command-gmx-solvate
*************************************************************
'

cd gromacs/solvation

gmx editconf -f ../top/$protein_name.pdb_processed.gro -o ./$protein_name.pdb_newbox.gro -c -d 1.0 -bt $cell_shape

if [ "$box_manual" = true ] ; then
    sed -i '$ d' $protein_name.pdb_newbox.gro 
    echo "$box_dim" >> $protein_name.pdb_newbox.gro
fi

if [ "$box_empty" = true ] ; then
    echo "WATER" > $protein_name.pdb_newbox.gro
    echo " 0" >> $protein_name.pdb_newbox.gro
    echo "$box_dim" >> $protein_name.pdb_newbox.gro
fi

#gmx solvate -cp ./$protein_name.pdb_newbox.gro -cs $water_file -o ./$protein_name.pdb_solv.gro -p ../top/topol.top

echo "[Chikaterasu] water=$water water_file=$water_file"

if [ -n "$water_file" ]; then
    gmx solvate -cp ./$protein_name.pdb_newbox.gro -cs $water_file -o ./$protein_name.pdb_solv.gro -p ../top/topol.top
else
    gmx solvate -cp ./$protein_name.pdb_newbox.gro -o ./$protein_name.pdb_solv.gro -p ../top/topol.top
fi


cd ../..

if [ "$debug_level" = 2 ] ; then
    echo "[Chikaterasu] Debug level 2 set. Exiting after solvation."
    exit 0
fi

: '
*************************************************************
Add ions

On some builds GROMACS will complain that charge is not neutral.
Although the charge is like 0.0000001. So it might be a precision
issue. But of course we want to neutralize it.
The maxwarn flag helps in such a case. Otherwise, recompile
and hope for better results. Just make sure the topology
of the system is neutral at the end.
*************************************************************
'

cd gromacs/addions
cp ../../chika_mdp/ions.mdp ./ions.mdp

gmx grompp -f ./ions.mdp -c ../solvation/$protein_name.pdb_solv.gro -p ../top/topol.top -o ./ions.tpr -maxwarn 1
#exit 1

if [ "$specify_salt_concentration" = true ] ; then
    if [ "$magnesium" = false ] ; then
        printf "SOL" | gmx genion -s ions.tpr -o $protein_name.pdb_solv_ions.gro -p ../top/topol.top -conc $salt_concentration -neutral
    fi
    if [ "$magnesium" = true ] ; then
        printf "SOL" | gmx genion -s ions.tpr -o $protein_name.pdb_solv_ions.gro -p ../top/topol.top -conc $salt_concentration -neutral -pname MG -nname CL
        #exit 1
    fi
fi

if [ "$specify_salt_concentration" = false ] ; then
    if [ "$magnesium" = false ] ; then
        printf "SOL" | gmx genion -s ions.tpr -o $protein_name.pdb_solv_ions.gro -p ../top/topol.top -pname NA -nname CL -np $pos_ions -nn $neg_ions
    fi
    if [ "$magnesium" = true ] ; then
        printf "SOL" | gmx genion -s ions.tpr -o $protein_name.pdb_solv_ions.gro -p ../top/topol.top -pname MG -nname CL -np $pos_ions -nn $neg_ions
    fi
fi

cd ../..

if [ "$debug_level" = 3 ] ; then
    echo "[Chikaterasu] Debug level 3 set. Exiting after adding counterions."
    exit 0
fi

: '
*************************************************************
Optional distance restraints

Distance restraints can be used to guide specific atom–atom
distances (e.g., to maintain a known coordination geometry,
keep two domains near each other, or restrain a ligand).

They are *not required* for metal coordination if explicit
bonds (e.g., Zn–Sγ) are defined. Zn sites remain stable even
without DISRES.

To enable restraints:
1. Prepare "distance_restraints.itp"
2. Set enable_disres=true in your conf file
3. Ensure the chika_mdp files contain:

NVT / NPT:
    define = -DPOSRES -DDISRES
    disre  = simple

MD:
    define = -DDISRES
    disre  = simple

Always verify that atom indices in distance_restraints.itp
match the final topology after protonation, CYM conversion,
and hydrogen addition.
*************************************************************
'

if [ "$enable_disres" = true ] ; then
    cd gromacs/top
    cp ../../distance_restraints.itp ./

    if [[ ! -f ./distance_restraints.itp ]] ; then
        echo "[Chikaterasu] ERROR: distance_restraints.itp not found."
        exit 1
    fi

    # Insert DISRES include block
    sed -i '/Include Position restraint file/a ; Include distance restraints\n#ifdef DISRES\n#include "./distance_restraints.itp"\n#endif\n; Include Position restraint file' topol.top

    cd ../..

    echo "[Chikaterasu] Added distance_restraints.itp to topol.top (wrapped in #ifdef DISRES)."
    echo "[Chikaterasu] Reminder: DISRES restraints only apply if your MDP includes:"
    echo "              define = -DDISRES"
    echo "[Chikaterasu] Make sure atom indices in distance_restraints.itp match the final topology."

    read -p "[Chikaterasu] DISRES is ON. Continue?" dummy
fi

if [ "$enable_metal_bonds" = true ] ; then
    if [[ ! -f ./zn_bond.top ]] ; then
        echo "[Chikaterasu] ERROR: zn_bond.top not found in base directory."
        exit 1
    fi

    # Insert the metal–protein bond definitions before [ pairs ]
    sed -i "/\[ pairs ]/i $(sed ':a;N;$!ba;s/\n/\\n/g' zn_bond.top)" gromacs/top/topol.top

    echo "[Chikaterasu] Metal coordination bonds appended to topol.top (via zn_bond.top)."
    echo "[Chikaterasu] These are *explicit bonded interactions* and do not require DISRES."
    echo "[Chikaterasu] Verify bond lengths and force constants if using ions other than Zn2+."

    read -p "[Chikaterasu] Metal coordination bonds inserted. Continue?" dummy
fi

: '
*************************************************************
Energy minimization
*************************************************************
'

cd gromacs/emin
cp ../../chika_mdp/minim.mdp ./minim.mdp

gmx grompp -f ./minim.mdp -c ../addions/$protein_name.pdb_solv_ions.gro -p ../top/topol.top -o em.tpr -maxwarn 1
gmx mdrun -v -deffnm em

printf "Potential" | gmx energy -f em.edr -o ./potential.xvg

cd ../..

if [ "$debug_level" = 4 ] ; then
    echo "[Chikaterasu] Debug level 4 set. Exiting after energy minimization."
    exit 0
fi

: '
*************************************************************
Start the MD loop
*************************************************************
'

for i in `seq 1 $nruns`;

do
        # 1. NVT
        # NVT also generates a warning in the newer gromacs versions like this:
        #     Removing center of mass motion in the presence of position restraints
        #     might cause artifacts. When you are using position restraints to
        #     equilibrate a macro-molecule, the artifacts are usually negligible.
        # I never saw any problems here and gromacs also thinks it is fine like this.
        cd runs/nvt
        cp ../../chika_mdp/nvt.mdp ./nvt.mdp

        gmx grompp -f ./nvt.mdp -c ../../gromacs/emin/em.gro -r ../../gromacs/emin/em.gro -p ../../gromacs/top/topol.top -o nvt.tpr -maxwarn 1
        gmx mdrun -deffnm nvt -nb gpu -v

        if [ "$debug_level" = 5 ] ; then
            echo "[Chikaterasu] Debug level 5 set. Exiting after NVT equilibration."
            exit 0
        fi

        printf "Temperature" | gmx energy -f nvt.edr -o ./temperature.xvg
        cd ../..

        # 2. NPT
        cd runs/npt
        cp ../../chika_mdp/npt.mdp ./npt.mdp

        gmx grompp -f ./npt.mdp -c ../nvt/nvt.gro -r ../nvt/nvt.gro -t ../nvt/nvt.cpt -p ../../gromacs/top/topol.top -o npt.tpr -maxwarn 1
        gmx mdrun -deffnm npt -nb gpu -v

        if [ "$debug_level" = 6 ] ; then
            echo "[Chikaterasu] Debug level 6 set. Exiting after NPT equilibration."
            exit 0
        fi

        cd ../..

        # 3. MD
        cd runs/md

        cp ../../chika_mdp/md.mdp ./md.mdp

        # === Patch shear flow into this run's md.mdp copy only ===
        if [ "$shear_enabled" = "true" ]; then
            echo "[Chikaterasu] Shear flow enabled, rate=$shear_rate nm/ps"

            # 1. Single coupling group (GROMACS 2025 requires this with deform)
            # Patch the LOCAL copy (./md.mdp) instead of the template
            sed -i "s/^tc-grps[[:space:]]*=.*/tc-grps = System/" ./md.mdp
            sed -i "s/^tau_t[[:space:]]*=.*/tau_t   = 0.1/"       ./md.mdp
            sed -i "s/^ref_t[[:space:]]*=.*/ref_t   = $ref_t/"    ./md.mdp

            # 2. NVT
            sed -i "/^pcoupl[[:space:]]*=/ s/^/;/"          ./md.mdp
            sed -i "/^pcoupltype[[:space:]]*=/ s/^/;/"      ./md.mdp
            sed -i "/^tau_p[[:space:]]*=/ s/^/;/"           ./md.mdp
            sed -i "/^ref_p[[:space:]]*=/ s/^/;/"           ./md.mdp
            sed -i "/^compressibility[[:space:]]*=/ s/^/;/" ./md.mdp

            cat >> ./md.mdp << EOF
; Flow
; velocity [nm/ps]
; NOTE spce water appears the most stable for shear-simulations.
deform           = 0 0 0 0 0 $shear_rate
deform-init-flow = yes
EOF
        fi

        gmx grompp -f ./md.mdp -c ../npt/npt.gro -t ../npt/npt.cpt -p ../../gromacs/top/topol.top -o md.tpr -maxwarn 1

        # Note (2022-05-09): When running rheological (shear-flow) MD simulations using the `mdrun -deform` option,
        # certain systems may exhibit issues with Thread-MPI optimization. In such cases, using the fallback command
        # below resolves the problem, though it disables multi-thread optimization:
        #   gmx mdrun -deffnm md -ntmpi 1 -v
        # For most modern hardware, the standard command works as expected.
        gmx mdrun -deffnm md -nb gpu -v

        cd ../..

        # Copy the data
        mkdir -p runs/md_$i
        mkdir -p runs/nvt_$i
        mkdir -p runs/npt_$i
        
        mv runs/md/* runs/md_$i/
        mv runs/nvt/* runs/nvt_$i/
        mv runs/npt/* runs/npt_$i/
        
        mkdir -p runs/md
        mkdir -p runs/nvt
        mkdir -p runs/npt
 
        # End the run
        echo [Chikaterasu] Run $i finished. Yay!
done

exit 0 
