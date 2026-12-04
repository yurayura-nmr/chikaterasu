#!/bin/bash

: '
*************************************************************
Chikaterasu Analysis

Erik Walinda
Kyoto University
Graduate School of Medicine

Change log: see github
*************************************************************
'

: '
*************************************************************
Manually setup parameters for the run
What will be analyzed?
How many runs? 
etc.
*************************************************************
'
cleanup=true
on_the_fly=false    # analyze a currently active run or a run that has been aborted (i.e., chikaterasu.sh did not finish and thus did not rename folder md to md_1)

# == Most important parameters (most often set wrong :)) ==
dna=false           # DNA or protein?
fit=true            # rot_trans fit before analysis. Avoid this for if studying alignment per se (e.g. rheology, rot. diffusion)
pbc=mol             # mol (default) or nojump (for protein complexes)

# == Where are the data? How many runs? ==
proc_folder="md_"   # PREFIX for folders, e.g. md for md_1, md_2, ...
nruns=1             # total number of runs (3 ~ 20)
anatime=0           # analyze frames starting at time t [ps]

# == What to analyze? ==
rmsd=true
rmsf=true
traj=true
vmd=false           # Creates a folder vmd with ready-to-use gro/xtc file for viewing in VMD or to start a new universe in MDAnalysis
gyration=false      # Calculate radius of gyration
hbond=false         # Analyze hydrogen bonding pattern
distance=false      # Analyze specific distance/s over time
sasa=false
pca=false
contactmap=false    # Draw contact map (mean-smallest-distance map)
dssp=false          # Analyze secondary structure using DSSP definition
dipole=false

hbond_ATP=false     # Custom function for ATP research; have to specify group number "13" instead of name "ATP"
domain_angle=false  # Custom function for diUb research

paxis=false         # Use gromacs to calculate principal axis. This can flip the axis since vector is unsigned.
signedPaxis=false   # Do we want to get the signed vector of the principal axis? Requires helper script [chika_paxis.py] 

indexFileProvided=false  # Are you providing a file with the atom numbers for analysis? [chika.ndx]

dt=10               # time interval for various analysis functions     [ps] e.g. rms, rmsf, hbond
traj_dt=1000        # time interval for functions producing huge files [ps] e.g. traj
mu=2.273            # Dipole moment of water. spc: 2.273 | tip4p/2005: 2.38

: '
*************************************************************
Extra analysis options for dimers, multimers, or multiple chains?

If multiple similar domains, it might be difficult to get a consistent RMSD etc., 
since for each timestep the fitting to the initial frame structure will be different.

indexFileProvided: 
Are you providing a file with the atom numbers for analysis? [chika.ndx]
(if yes: provide a chika.ndx file in main folder). 
This specifies what atom groups to analyze.
For example, to get RMSD or RMSF of a single domain, use gmx make_ndx to extra
C-alpha atoms for a given region and save the resulting index.ndx as chika.ndx
*************************************************************
'
nchains=3                   # number of chains in the chika.ndx file 


: '
*************************************************************
For distance calculation.
Specify the two atoms between which the distance
is to be calculated from the topology file.
Splitting into domain of a multidomain protein
is not necessary for this.

Pair 1 is atom1-atom2 
Pair 2 is atom3-atom4
*************************************************************
'
atom1=701
atom2=1931
atom3=701
atom4=1931

: '
*************************************************************
For domain angle analysis

Not very sophisticated code at the moment.
Specify 0 / 1 for the distal and proximal subunits.

This means:

0    the first set of atoms in the PDB, e.g. atoms 1 - 1230
1    the second set of atoms in the PDB,e.g. atoms 1231 - ...

distal    GLQ is the identifier for distal Ub
              except in linear diUb, where it is GLY
proximal  LYQ is the identifier for proximal Ub
              except in linear diUb, where it is MET
*************************************************************
'
lineardiub=false    # custom for domain angle. Proximal/distal treatment differs.
distal_ID=0 
proximal_ID=1 

: '
*************************************************************
Setup directories for the run
*************************************************************
'
# All paths below (including rm -rf results) are relative to this script's folder
cd "$(dirname "$0")" || exit 1

read -p "[Chikaterasu] Starting analysis." dummy

if [ "$cleanup" = true ] ; then
    read -p "[Chikaterasu] Chikaterasu will clean up the results folder to save disk space! Abort with [CTRL+C] if necessary." dummy
    rm -rf results
fi


: '
*************************************************************
Start the analysis
Loops over all data
*************************************************************
'

for i in `seq 1 $nruns`;

do

  mkdir -p results
  mkdir -p results/$proc_folder
  mkdir -p results/$proc_folder/rmsd
  mkdir -p results/$proc_folder/rmsf
  mkdir -p results/$proc_folder/traj
  mkdir -p results/$proc_folder/dssp
  mkdir -p results/$proc_folder/energy
  mkdir -p results/$proc_folder/gyration
  mkdir -p results/$proc_folder/mindist
  mkdir -p results/$proc_folder/sasa
  mkdir -p results/$proc_folder/hbond
  mkdir -p results/$proc_folder/pca
  mkdir -p results/$proc_folder/vmd
  mkdir -p results/$proc_folder/distance
  mkdir -p results/$proc_folder/domain_angle
  mkdir -p results/$proc_folder/paxis
  mkdir -p results/$proc_folder/contact_map
  mkdir -p results/$proc_folder/dipole

  : '
  *************************************************************
  Copy trajectory 
  Go to folder of interest
  *************************************************************
  '
  if [ "$on_the_fly" = true ] ; then
    read -p "[Chikaterasu] Chikaterasu will try to analyze a currently on-going run! Abort if necessary." dummy
    cp ./runs/md/md.xtc ./results/$proc_folder/
    cp ./runs/md/md.tpr ./results/$proc_folder/
    cd ./results/$proc_folder  
  fi
  
  if [ "$on_the_fly" = false ] ; then
    cp ./runs/$proc_folder$i/md.xtc ./results/$proc_folder/
    cp ./runs/$proc_folder$i/md.tpr ./results/$proc_folder/
    cd ./results/$proc_folder  
  fi

  : '
  *************************************************************
  Make NDX file of system
  If multiple chains, have to split chains at this point
  See old version of nicoterasu for details

  Currently, a syntax error in make_ndx; but for non-Water
  this does not seem to matter, since group is alread there?
  *************************************************************
  '
  gmx editconf -f md.tpr -o target.pdb 
  printf "non-Water\nq\n" | gmx make_ndx -f target.pdb -o target.ndx

  : '
  *************************************************************
  Make TPR file of system
  [non-water atoms]
  This is useful for keeping cofactors such as ZN ions in the
  analysis. Choosing protein only here is also OK, but it
  discards such cofactors.
  *************************************************************
  '
  printf "non-Water" | gmx convert-tpr -s md.tpr -n target.ndx -o md_target.tpr

  : '
  *************************************************************
  Make XTC file of system
  Create a XTC trajectory file of only the desired part of the 
  system, e.g. only protein A or protein B
  This step went wrong in earlier versions (mayuterasu).
  The current implementation should work for 1 protein.
  DNA/protein complexes may require a different setup here
  Keep md_full for other analysis (e.g. protein-solvent IA)
  *************************************************************
  '
  printf "non-Water" | gmx trjconv -s md_target.tpr -f md.xtc -n target.ndx -o md_target.xtc

  mv md.xtc md_full.xtc  # original file still contains all atoms (solvent, ions)


  : '
  *************************************************************
  Remove PBC
  This may be tricky for DNA and protein-prtotein complexes.
  See old version of nicoterasu for details.
  For now, only simple protein behaviour is implemented.
  *************************************************************
  '
  printf "\n**************** PBC Removal ***************\n\n"
  
  if [ "$dna" = true ] ; then
      printf "DNA\nSystem" | gmx trjconv -s md_target.tpr -f md_target.xtc -center -ur compact -pbc $pbc -o md_target_centered_no_PBC.xtc
  fi
  if [ "$dna" = false ] ; then
      printf "Protein\nSystem" | gmx trjconv -s md_target.tpr -f md_target.xtc -center -ur compact -pbc $pbc -o md_target_centered_no_PBC.xtc
  fi


  : '
  *************************************************************
  Rot-trans fit
  Not good for Rheo-MD, since we want to study alignment
  For normal protein studies, it should be no problem to default this.
  For DNA, sometimes tricky, see nicoterasu for details
  *************************************************************
  '
  if [ "$fit" = true ] ; then
      if [ "$dna" = true ] ; then
          printf "DNA\nSystem" | gmx trjconv -s md_target.tpr -f md_target_centered_no_PBC.xtc -fit rot+trans -o md_fit.xtc
      fi
      if [ "$dna" = false ] ; then
          printf "Backbone\nSystem" | gmx trjconv -s md_target.tpr -f md_target_centered_no_PBC.xtc -fit rot+trans -o md_fit.xtc
      fi
  fi
  if [ "$fit" = false ] ; then
      if [ "$dna" = true ] ; then
          printf "DNA\nSystem" | gmx trjconv -s md_target.tpr -f md_target_centered_no_PBC.xtc -fit trans -o md_fit.xtc
      fi
      if [ "$dna" = false ] ; then
          printf "Backbone\nSystem" | gmx trjconv -s md_target.tpr -f md_target_centered_no_PBC.xtc -fit trans -o md_fit.xtc
      fi
   fi

  : '
  *************************************************************
  All file preparations and manipulations done. 
  Can start analysis now.
  *************************************************************
  '
  echo "[Chikaterasu] Run $i of $nruns : Starting analysis..."

  : '
  *************************************************************
  RMSD
  C-alpha atoms
  DNA version not implemeted yet.
  *************************************************************
  '
  printf "\n**************** RMSD Analysis ***************\n\n"
  
  if [ "$rmsd" = true ] ; then
      if [ "$indexFileProvided" = false ] ; then
          printf "C-alpha\nC-alpha" | gmx rms -s md_target.tpr -f ./md_fit.xtc -o ./rmsd/rmsd.xvg -fit rot+trans
      fi
      if [ "$indexFileProvided" = true ] ; then
          printf "[Chikaterasu] Using index file (chika.ndx). Expect 2 group prompts (fit, RMSD) for each of the %s chains.\n\n" "$nchains"
          for k in `seq 1 $nchains`;
          do
              gmx rms -s md_target.tpr -f ./md_fit.xtc -o ./rmsd/selected_region_rmsd_$k.xvg -n ../../chika.ndx -fit rot+trans
          done
      fi
   fi

  : '
  *************************************************************
  RMSF
  C-alpha atoms
  DNA version not implemeted yet.
  *************************************************************
  '
  printf "\n**************** RMSF Analysis ***************\n\n"
  
  if [ "$rmsf" = true ] ; then
      if [ "$indexFileProvided" = false ] ; then
          printf "C-alpha\n" | gmx rmsf -s md_target.tpr -f ./md_fit.xtc -o ./rmsf/rmsf.xvg -fit -res -b $anatime
      fi
      if [ "$indexFileProvided" = true ] ; then
          printf "[Chikaterasu] Using index file (chika.ndx). Expect 1 group prompt (RMSF) for each of the %s chains.\n\n" "$nchains"
          for j in `seq 1 $nchains`;
          do
              gmx rmsf -s md_target.tpr -f ./md_fit.xtc -o ./rmsf/selected_region_rmsf_$j.xvg -n ../../chika.ndx -fit -res -b $anatime
          done
      fi
  fi

  : '
  *************************************************************
  PDB frames
  Extract PDB frames for pymol analysis.
  Choose dt wisely or the file will be huge.
  Splitting the chains for pymol analysis not implemented yet.
  *************************************************************
  '
  if [ "$traj" = true ] ; then
      printf "System" | gmx trjconv -f md_fit.xtc -s md_target.tpr -o ./traj/traj.pdb -dt $traj_dt # -pbc mol -pbc nojump
  fi

  : '
  *************************************************************
  VMD output
  If we want to open the xtc-trajectory in VMD, we need a gro
  file of our target (system without water) topology.
  Note that VMD can read (traj) pdb files as it is.
  *************************************************************
  '
  if [ "$vmd" = true ] ; then
      cp md_fit.xtc ./vmd/ 
      gmx editconf -f md_target.tpr -o ./vmd/md.gro
  fi

  : '
  *************************************************************
  Hydrogen bonding analysis
  This part of the code is not very general.
  In the future optimization is required.
  For example, could specify in the option section:
  * Protein/Water
  * Main-chain/Main-chain
  etc. 
  And then check by if statements, which one to do
  *************************************************************
  '
  if [ "$hbond" = true ] ; then
       printf "\n**************** Hydrogen Bonding Analysis ***************\n\n"
      cd hbond
      printf "MainChain+H\nMainChain+H" | gmx hbond-legacy -f ../md_target.xtc -s ../md_target.tpr -hbm -hbn hbond.ndx -num backbone_backbone.xvg -dt $dt
      
      # *************************************************************
      # Extract specific hydrogen bonds in table-form using Justin's script
      # * Uses the accessory script plot_hbmap.pl. The script is provided in the custom_analysis directory.
      # * Requires that plot_hbmap.pl is in the PATH and is executable. At present, Chikaterasu does not automatically copy that script here.
      #   (so for now, the easiest fix may be to copy plot_hbmap.pl into /usr/local/bin and make it executable.
      
      # [Caution]
      # * Syntax of plot_hbmap.pl requires that the .ndx file (e.g., analyze.ndx) # contains only the [hbonds...] section (e.g. [ hbonds_MainChain+H ]) and only the atom numbers herein.
      #   (so, there should be no other sections in this file; this would confuse the final output).
      # * To achieve that, we use awk to so that only this section is in the data is in the ndx that will be the input for the perl script.

      # read -p "[Chikaterasu] Make sure that plot_hbmap.pl is in the PATH and executable." dummy
      echo "[Chikaterasu] Attempting to call the perl script for hydrogen bond analysis (make sure it is in path and exectuable)."
      awk '/hbond/{y=1;next}y' hbond.ndx > analyze.ndx
      plot_hbmap.pl -s ../target.pdb -map hbmap.xpm -index analyze.ndx

      # *************************************************************

      # Continue with other hydrogen bond analyses ...
      printf "Protein\nProtein" | gmx hbond-legacy -f ../md_target.xtc -s ../md_target.tpr -hbm -hbn -num protein_protein.xvg -dt $dt

      #printf "Protein\nWater" | gmx hbond-legacy -f md_full.xtc -s md.tpr -num hbond/protein_water.xvg
      if [ "$hbond_ATP" = true ] ; then
          printf "Protein\n13" | gmx hbond-legacy -f ../md_full.xtc -s ../md.tpr -num protein_ATP.xvg
          printf "Water\n13" | gmx hbond-legacy -f ../md_full.xtc -s ../md.tpr -num ATP_water.xvg
      fi
      cd ..
  fi

  : '
  *************************************************************
  Contact map
  Mean smallest distance between residue pairs (gmx mdmat),
  drawn as a colour EPS (+ PDF/PNG if tools are available).
  Heavy atoms of the whole molecule are used (Protein-H / DNA).
  Output: contact_map/contact_map.eps  (data: dm.xpm, dmdm.xvg)
  *************************************************************
  '
  if [ "$contactmap" = true ] ; then
      printf "\n************** Contact Map Analysis *************\n\n"
      cd contact_map
 
      if [ "$dna" = true ] ; then
          cm_group="DNA"
      else
          cm_group="Protein-H"
      fi
 
      # Mean smallest distance between residues -> dm.xpm
      # md_fit.xtc is used (PBC removed, same frames as other analyses)
      printf "$cm_group\n" | gmx mdmat -f ../md_fit.xtc -s ../md_target.tpr -mean dm.xpm -no dmdm.xvg \
                                      -t ${cm_cutoff:-1.0} -nlevels ${cm_levels:-50} -b $anatime -dt $dt
 
      # Colour EPS. -rainbow converts the white end of the scale to blue/red
      # and fills in a rainbow in between (publication-style look).
      gmx xpm2ps -f dm.xpm -o contact_map.eps -rainbow ${cm_rainbow:-blue} \
                 -title none -legend both -diag none -bx 8 -by 8
 
      # PNG + PDF via a small python helper (needs python with numpy + matplotlib).
      # Reads dm.xpm directly; no extra GROMACS tools or ghostscript needed.
      cat > xpm2png.py <<'PYEOF'
import re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
 
xpm, out, vmax = sys.argv[1], sys.argv[2], float(sys.argv[3])
lines = open(xpm).read().splitlines()
 
# colour code -> value, from the legend lines:  "A  c #FFFFFF " /* "0.5" */
code2val = {}
xaxis, yaxis, rows = [], [], []
for ln in lines:
    m = re.match(r'\s*"(.+?)\s+c\s+#\w+\s*"\s*/\*\s*"([^"]*)"', ln)
    if m:
        try: code2val[m.group(1)] = float(m.group(2))
        except ValueError: pass
        continue
    m = re.match(r'\s*/\*\s*([xy])-axis:\s*(.*?)\s*\*/', ln)
    if m:
        vals = [float(v) for v in m.group(2).split()]
        (xaxis if m.group(1) == "x" else yaxis).extend(vals)
        continue
    m = re.match(r'\s*"([^"]+)"\s*,?\s*$', ln)
    if m and len(m.group(1).split()) == 1:
        rows.append(m.group(1))
 
# first token of the "W H ncolors cpp" line is not a data row; drop it
w = len(rows[-1])
rows = [r for r in rows if len(r) == w]
cpp = len(next(iter(code2val)))
data = np.array([[code2val.get(r[i:i+cpp], np.nan) for i in range(0, len(r), cpp)]
                 for r in rows])                      # first row = top (largest y)
 
x0, x1 = (xaxis[0], xaxis[-1]) if xaxis else (0, data.shape[1])
y0, y1 = (yaxis[0], yaxis[-1]) if yaxis else (0, data.shape[0])
fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(data, origin="upper", cmap="RdYlBu", vmin=0, vmax=vmax,
               extent=[x0 - .5, x1 + .5, y0 - .5, y1 + .5], interpolation="nearest")
ax.set_xlabel("Residue"); ax.set_ylabel("Residue")
fig.colorbar(im, ax=ax, label="Mean smallest distance (nm)")
fig.tight_layout()
fig.savefig(out + ".png", dpi=300)
fig.savefig(out + ".pdf")
PYEOF
      pycmd=""
      if command -v python3 >/dev/null 2>&1 ; then pycmd=python3 ; elif command -v python >/dev/null 2>&1 ; then pycmd=python ; fi
      if [ -n "$pycmd" ] ; then
          $pycmd xpm2png.py dm.xpm contact_map ${cm_cutoff:-1.0} || echo "[Chikaterasu] contact map PNG failed (python/matplotlib missing?)"
      else
          echo "[Chikaterasu] python not found - only contact_map.eps was written."
      fi
 
      cd ..
  fi

  : '
  *************************************************************
  Radius of gyration
  *************************************************************
  '  
  printf "\n************** Gyration Analysis *************\n\n"
  
  if [ "$gyration" = true ] ; then
      if [ "$dna" = false ] ; then
          printf "Protein\n" | gmx gyrate -s md_target.tpr -f md_fit.xtc -o gyration/gyr.xvg -b $anatime
      fi
      if [ "$dna" = true ] ; then
          printf "DNA\n" | gmx gyrate -s md_target.tpr -f md_fit.xtc -o gyration/gyr.xvg -b $anatime
      fi
  fi

  : '
  *************************************************************
  DSSP
  *************************************************************
  '
  printf "\n************** DSSP (Secondary Structure) Analysis *************\n\n"
  if [ "$dssp" = true ] ; then
      cd dssp      
      gmx dssp -s ../md_target.tpr -f ../md_fit.xtc -b $anatime      
      cd ..
  fi

  : '
  *************************************************************
  Principal axes of inertia
  
  Principal axis can be plotted with the script: 
  md_plot_paxis_tip_overtime.py
  
  or MD analysis (python).
  If using GROMACS, need to remove header and time column.
  *************************************************************
  '
  if [ "$paxis" = true ] ; then
      if [ "$dna" = false ] ; then
          printf "Protein\n" | gmx principal -s md_target.tpr -f md_fit.xtc -a1 paxis/major_principal_axis.xvg -b $anatime 
      fi
      if [ "$dna" = true ] ; then
          printf "DNA\n" | gmx principal -s md_target.tpr -f md_fit.xtc -a1 paxis/major_principal_axis.xvg -b $anatime 
      fi
   fi

  : '
  *************************************************************
  SASA
  Calculate the surface accessible area for all residues of
  the protein and its standard deviation.
  The order of chains in the output file should be the same
  as in the topology, i.e. GLQ: distal, LYQ: proximal.
  *************************************************************
  '
  if [ "$sasa" = true ] ; then
      if [ "$indexFileProvided" = false ] ; then
          printf "Protein\n" | gmx sasa -s md_target.tpr -f md_fit.xtc -or sasa/sasa_by_residue.xvg -oa sasa/sasa_by_atom.xvg -b $anatime
      fi
      if [ "$indexFileProvided" = true ] ; then
          printf "[Chikaterasu] Using index file (chika.ndx). Expect 1 selection prompt (surface) for each of the %s chains.\n\n" "$nchains"
          for j in `seq 1 $nchains`;
          do
              printf "[Chikaterasu] Chain %s: enter group %s (index groups are numbered from 0).\n\n" "$j" "$((j-1))"
              gmx sasa -s md_target.tpr -f md_fit.xtc -n ../../chika.ndx -or sasa/sasa_by_residue_$j.xvg -oa sasa/sasa_by_atom_$j.xvg -b $anatime
          done
      fi
  fi
  
  : '
  *************************************************************
  Distance analysis
  Atoms are specificed in the options section.
  *************************************************************
  : '
  if [ "$distance" = true ] ; then
      rm ./distance/chikaterasu.ndx
      echo "[ Chikaterasu Distance $atom1 to Residue $atom2 ]" > ./distance/chikaterasu.ndx
      echo "$atom1 $atom2" >> ./distance/chikaterasu.ndx

      printf "0\n" | gmx distance -f md_fit.xtc -s md_target.tpr -n ./distance/chikaterasu.ndx -oall ./distance/distance.xvg

      mv ./distance/distance.xvg ./distance/distance_1.xvg
      rm ./distance/chikaterasu.ndx

      echo "[ Chikaterasu Distance $atom3 to Residue $atom4 ]" > ./distance/chikaterasu.ndx
      echo "$atom3 $atom4" >> ./distance/chikaterasu.ndx

      printf "0\n" | gmx distance -f md_fit.xtc -s md_target.tpr -n ./distance/chikaterasu.ndx -oall ./distance/distance.xvg
      mv ./distance/distance.xvg ./distance/distance_2.xvg
  fi


  : '
  *************************************************************
  Dipole analysis of solvent (untested)
  *************************************************************
  : '
  if [ "$dipole" = true ] ; then
      #printf "0\n" | gmx distance -f md_fit.xtc -s md_target.tpr -n ./distance/chikaterasu.ndx -oall ./distance/distance.xvg
      gmx dipoles -P 1 -o ./dipole/dip_test -mu $mu -mumax 5.0 -f md_full.xtc -s md.tpr
  fi
  
  : '
  *************************************************************
  Principal component analysis
  Entropy calculation is found in gromacs thermochemistry.cpp
  calcSchlitterEntropy() (Chem. Phys. Lett. 215;6 1993)
  *************************************************************
  : '
  if [ "$pca" = true ] ; then
      echo "[ Chikaterasu ] PCA analysis will take a while ..."

      if [ "$indexFileProvided" = false ] ; then
          echo "[ Chikaterasu ] 1. Building covariance matrix ..."
          printf "Backbone\nBackbone" | gmx covar -s md_target.tpr -f md_fit.xtc -o pca/eigenval.xvg -av pca/average.pdb -b $anatime

          echo "[ Chikaterasu ] 2. Analyze first three eigenvectors ..."
          printf "Backbone\nBackbone" | gmx anaeig -s md_target.tpr -f md_fit.xtc -first 1 -last 3 -extr pca/extreme_pcavec.pdb -nframes 30 -entropy

          echo "[ Chikaterasu ] 3. Plot first 3 PCA vectors as 2D maps ..."
          printf "Backbone\nBackbone" | gmx anaeig -s md_target.tpr -f md_fit.xtc -2d pca/2dproj_12.xvg -first 1 -last 2
          printf "Backbone\nBackbone" | gmx anaeig -s md_target.tpr -f md_fit.xtc -2d pca/2dproj_13.xvg -first 1 -last 3
      fi

      if [ "$indexFileProvided" = true ] ; then
          printf "[Chikaterasu] Using index file (chika.ndx). Running PCA for each of the %s chains (groups auto-selected).\n\n" "$nchains"
          for j in `seq 1 $nchains`;
          do
              g=$((j-1))   # index groups are numbered from 0

              echo "[ Chikaterasu ] Chain $j (group $g): 1. Building covariance matrix ..."
              printf "$g\n$g\n" | gmx covar -s md_target.tpr -f md_fit.xtc -n ../../chika.ndx -o pca/eigenval_$j.xvg -av pca/average_$j.pdb -v pca/eigenvec_$j.trr -l pca/covar_$j.log -b $anatime

              echo "[ Chikaterasu ] Chain $j (group $g): 2. Analyze first three eigenvectors ..."
              printf "$g\n$g\n" | gmx anaeig -s md_target.tpr -f md_fit.xtc -n ../../chika.ndx -v pca/eigenvec_$j.trr -first 1 -last 3 -extr pca/extreme_pcavec_chain${j}_.pdb -nframes 30 -entropy

              echo "[ Chikaterasu ] Chain $j (group $g): 3. Plot first 3 PCA vectors as 2D maps ..."
              printf "$g\n$g\n" | gmx anaeig -s md_target.tpr -f md_fit.xtc -n ../../chika.ndx -v pca/eigenvec_$j.trr -2d pca/2dproj_12_$j.xvg -first 1 -last 2
              printf "$g\n$g\n" | gmx anaeig -s md_target.tpr -f md_fit.xtc -n ../../chika.ndx -v pca/eigenvec_$j.trr -2d pca/2dproj_13_$j.xvg -first 1 -last 3
          done
      fi
  fi

  : '
  *************************************************************
  Signed principal axes analysis
  *************************************************************
  : '
  if [ "$signedPaxis" = true ] ; then
      
      # loop over trajectory
      dt="10"                 # ideally 10 for finest sampling
      steps="20000"           # ideally 20000 for 0.2 microsecond

      # copy helper script
      cp ../../chika_paxis.py ./paxis/
      cp ../../chika_paxis_DNA.py ./paxis/

      if [ "$dna" = false ] ; then
          for j in `seq 0 $steps`;
          do
            rm ./paxis/\#*
            echo "Step $j of $steps"
            currentFrame=$((j * dt))
            printf "Protein \nq\n" | gmx trjconv -s md_target.tpr -f md_fit.xtc -o ./paxis/test.pdb -b $currentFrame -e $currentFrame

            cd paxis
            python chika_paxis.py >> output.txt
            cd ..
            #exit 1
            done
      fi
      if [ "$dna" = true ] ; then
          for j in `seq 0 $steps`;
          do
            rm ./paxis/\#*
            echo "Step $j of $steps"
            currentFrame=$((j * dt))
            printf "DNA \nq\n" | gmx trjconv -s md_target.tpr -f md_fit.xtc -o ./paxis/test.pdb -b $currentFrame -e $currentFrame
            #rm *moi*
            #rm *paxis*
            #printf "DNA\n" | gmx principal -s md_target.tpr -f md_fit.xtc -a1 paxis/major_principal_axis.xvg -b $currentFrame -e $currentFrame
            cd paxis
            #python chika_paxis_DNA.py >> output.txt
            
            find_pair test.pdb bpfile.dat
            analyze bpfile.dat

            # Not in all frames will 3DNA find the helix axis (too skewed?)
            if grep -q "Helix:" test.out; then
                echo -n " " $currentFrame "  " >> output.txt
            else
                echo Could not find helix axis in frame $currentFrame
            fi
            grep "Helix:" test.out >  a.txt
            awk '{print $2 "  " $3 "  " $4}' a.txt >> output.txt
            cd ..
            #exit 1
          done
      fi
  fi
  
  : '
  *************************************************************
  Domain angle analysis
  Not very sophisticated code.
  Have to specify in the header, which GROMACS atom group is
  proximal Ub and which one is distal Ub.
  Currently, using [del 0-14] so that I have to specify only
  0 / 1 for distal proximal.
 
  untested ... continue here!

  Currently testing (2018-02-27) ... hope this goes well!
  after output.txt is written, do the rest (plotting, converg.
  outside of chikaterasu; plot in dropbox etc.)
  *************************************************************
  '
  if [ "$domain_angle" = true ] ; then
      if [ "$lineardiub" = false ] ; then
          printf "splitch 0\ndel 0-14\nq\n" | gmx make_ndx -f md_target.tpr -o ./domain_angle/test.ndx
      fi
      if [ "$lineardiub" = true ] ; then
          printf "r 1-76\nr 77-152\ndel 0-14\nq\n" | gmx make_ndx -f md_target.tpr -o ./domain_angle/test.ndx
      fi

      # static structures - for testing
      printf "$proximal_ID \nq\n" | gmx editconf -f md_target.tpr -n ./domain_angle/test.ndx -o ./domain_angle/proximal_initial.pdb
      printf "$distal_ID \nq\n" | gmx editconf -f md_target.tpr -n ./domain_angle/test.ndx -o ./domain_angle/distal_initial.pdb

      #exit 1
      : '
      Using python here to do the domain angle fitting.

      Reference   Proximal
      Mobile      Distal

      Thus, we are superimposing distal onto proximal Ub.
      Using only residues 1-70, i.e. rigid part of Ub.
      '


      # Make python script

      VAR1=$(cat <<EOF
from math import *
import transformations

from MDAnalysis import *
from MDAnalysis.analysis.align import *
from MDAnalysis.analysis.rms import rmsd

ref     = Universe('./proximal.pdb')
mobile  = Universe('./distal.pdb')

mobile0 = mobile.atoms.CA.positions - mobile.atoms.center_of_mass()
ref0    = ref.atoms.CA.positions    - ref.atoms.center_of_mass()

mobileR = mobile0[0:70]
refR    = ref0[0:70]

R, rmsd = rotation_matrix(mobileR, refR)

#print R
q = transformations.quaternion_from_matrix(R)

print rmsd, "\t", degrees(2*np.arccos(q[0]))
EOF
      )

      echo "${VAR1}" > ./domain_angle/chika_domain_angle.py
      cp ../../transformations.py ./domain_angle/
      #exit 1

      # loop over trajectory
      dt="10"                 # ideally 10 for finest sampling
      steps="10000"           # ideally 10000 for 0.1 microsecond

      for j in `seq 0 $steps`;
      do
        rm ./domain_angle/\#*
        echo "Step $j of $steps"
        currentFrame=$((j * dt))
        printf "$proximal_ID \nq\n" | gmx trjconv -s md_target.tpr -f md_fit.xtc -n ./domain_angle/test.ndx -o ./domain_angle/proximal.pdb -b $currentFrame -e $currentFrame
        printf "$distal_ID \nq\n" | gmx trjconv -s md_target.tpr -f md_fit.xtc -n ./domain_angle/test.ndx -o ./domain_angle/distal.pdb -b $currentFrame -e $currentFrame

        cd domain_angle
        #cp ../../chika_domain_angle.py .
        python chika_domain_angle.py >> output.txt
        cd ..
        #exit 1
      done
  fi
  #exit 1

  : '
  *************************************************************
  Store folder correctly
  *************************************************************
  '
  cd ../..
  mv results/$proc_folder results/$proc_folder$i

  echo "[Chikaterasu] Run $i of $nruns finished!"

done
