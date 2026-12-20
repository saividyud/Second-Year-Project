METISSE MIST hydrogen tracks for POSPE

These files are not committed to GitHub because they are large external track data.

To use them:

1. Put this folder somewhere convenient.
2. From inside the Hydrogen directory, extract the archives:

   cd /path/to/MIST_METISSE_tracks_for_student/Hydrogen
   tar -xJf MIST_v1.2_feh_p0.00_afe_p0.0_vvcrit0.0_EEPS.txz
   tar -xJf MIST_v1.2_feh_m0.25_afe_p0.0_vvcrit0.0_EEPS.txz
   tar -xJf MIST_v1.2_feh_m0.50_afe_p0.0_vvcrit0.0_EEPS.txz

3. Point POSPE+METISSE to the Hydrogen directory:

   export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_METISSE_tracks_for_student/Hydrogen

These tracks cover the metallicities used by the example branch:
- Z=0.0142857, approximately solar, [Fe/H]=0.00
- Z=0.0080334, [Fe/H]=-0.25
- Z=0.0045175, metal-poor, [Fe/H]=-0.50

SSE-only runs and plotting existing output files do not need these tracks.
METISSE runs do need them.
