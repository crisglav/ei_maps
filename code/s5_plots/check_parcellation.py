
import os
import nibabel as nib
import numpy as np

# Below parcellations where integers were assigned to all positions inside the brain (1 - 2460), either by column (fortran) or by row (C)

# Parcellation in Fortran order
par_f = nib.load(os.path.join('..', '..','data', 'templates','parcellation.nii')).get_fdata()
mask_f = par_f != 0

# This gives numbers extracted by rows, which were assigned by columns: 706, 938, 1174, ... 1740
print(par_f[mask_f])

# Parcellation in C order
par_c = nib.load(os.path.join('..', '..','data', 'templates','parcellation_c.nii')).get_fdata()
mask_c = par_c != 0

# This gives numbers extracted by rows, which were assigned by rows: 1,2,3 ... 2459
print(par_c[mask_c])

# In both cases the logical mask is the same, what changes is the order in which numbers were assigned in the parcellation
assert np.array_equal(mask_f, mask_c)

# Below parcellation where integer were assinged to cortical positions only (1 - 1210) in C order
par_cortical = nib.load(os.path.join('..', '..','data', 'templates','parcellation_c_cortical.nii')).get_fdata()
mask_cortical = par_cortical != 0
# This gives numbers extracted by rows, which were assigned by rows: 1,2,3 ... 1210
print(par_cortical[mask_cortical])
