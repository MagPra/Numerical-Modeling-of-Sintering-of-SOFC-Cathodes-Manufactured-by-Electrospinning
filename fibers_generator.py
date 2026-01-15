import porespy as ps
import numpy as np
import matplotlib.pyplot as plt
from skimage.morphology import skeletonize
from scipy.ndimage import distance_transform_edt
from sklearn.decomposition import PCA
import heapq
import os
from PIL import Image
import scipy.io as sio
import pyvista as pv

voxels_per_dimension = 25  
porosity = 0.65  
radius = 1  
phi_max = 0  
theta_max = 30  
length = None 
maxiter = 30  

params_generic = {
    "shape": (voxels_per_dimension, voxels_per_dimension, voxels_per_dimension),
    "r": radius,
    "phi_max": phi_max,
    "theta_max": theta_max,
    "length": length,
    "maxiter": maxiter,
}

grid = ps.generators.cylinders(**params_generic, porosity=porosity)


material = (~grid.astype(bool)).astype(np.uint8)


skeleton = skeletonize(material)

from scipy.ndimage import label
skel_labels, num_fibers = label(skeleton)
print("Detected fibers:", num_fibers)

distance = distance_transform_edt(material)


fiber_props = {}


for i in range(1, num_fibers + 1):
    coords = np.column_stack(np.where(skel_labels == i))
    

    pca = PCA(n_components=1)
    pca.fit(coords)
    axis = pca.components_[0]

    radii = distance[skel_labels == i]
    r_med = np.median(radii)

    seed = coords[len(coords)//2]

    fiber_props[i] = {
        "axis": axis / np.linalg.norm(axis),
        "radius": r_med,
        "seed": tuple(seed)
    }

fiber_labels = np.zeros(material.shape, dtype=np.int32)
frozen = np.zeros(material.shape, dtype=bool)


pq = []

for i, p in fiber_props.items():
    s = p["seed"]
    fiber_labels[s] = i
    heapq.heappush(pq, (-distance[s], i, s))  

ANGLE_COS = np.cos(np.deg2rad(55))   
R_TOL = 0.5                          

neighbors = [(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1), 
             (-1, -1, 0), (1, -1, 0), (-1, 1, 0), (1, 1, 0), 
             (-1, 0, -1), (1, 0, -1), (0, -1, -1), (0, 1, -1), 
             (-1, -1, -1), (1, -1, -1), (-1, 1, -1), (1, 1, -1),
             (-1, -1, -1), (1, -1, -1), (-1, -1, 1), (1, -1, 1),
             (-1, 1, -1), (1, 1, -1), (-1, 1, 1), (1, 1, 1)]




while pq:
    _, i, v = heapq.heappop(pq)

    if frozen[v]: 
        continue

    axis = fiber_props[i]["axis"]
    r0 = fiber_props[i]["radius"]

    for d in neighbors:
        n = tuple(np.array(v) + np.array(d))

        if not (0 <= n[0] < material.shape[0] and
                0 <= n[1] < material.shape[1] and
                0 <= n[2] < material.shape[2]):
            continue

        if not material[n]:  
            continue


        if fiber_labels[n] == 0:  
            
            vec = np.array(n) - np.array(fiber_props[i]["seed"])
            if np.linalg.norm(vec) == 0:
                continue

            cosang = abs(np.dot(vec, axis)) / np.linalg.norm(vec)
            if cosang < ANGLE_COS:  
                continue

            
            if abs(distance[n] - r0) > R_TOL:  
                continue

            fiber_labels[n] = i
            heapq.heappush(pq, (-distance[n], i, n))

        elif fiber_labels[n] != i:  
            frozen[n] = True  

            



unique_labels = np.unique(fiber_labels)
unique_labels = unique_labels[unique_labels > 0]  
num_unique_fibers = len(unique_labels)
print(f"Number of unique fibers: {num_unique_fibers}")


num_material_voxels = np.sum(material)
num_labeled_voxels = np.sum(fiber_labels > 0)
print(f"Material voxels in grid: {num_material_voxels}")
print(f"Labeled material voxels: {num_labeled_voxels}")


plt.imshow(fiber_labels[:, :, fiber_labels.shape[2] // 2], cmap='tab20b') 
plt.colorbar()
plt.title(f'Labeled Fibers in 2D slice (total fibers: {num_unique_fibers})')
plt.show()


from skimage.measure import regionprops
properties = regionprops(fiber_labels)

fiber_areas = {fiber_label: np.sum(fiber_labels == fiber_label) for fiber_label in np.unique(fiber_labels)}

print(f'Fiber Areas: {fiber_areas}')

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection='3d')


unique_labels = np.unique(fiber_labels)
unique_labels = unique_labels[unique_labels > 0] 


output_dir_bmp = rf"D:\Master_thesis\simulation\Porespy\Porespy_bmp"
if not os.path.exists(output_dir_bmp):
    os.makedirs(output_dir_bmp)

for i in range(grid.shape[2]):
    img_data = (grid[:, :, i] * 255).astype(np.uint8)  
    img = Image.fromarray(img_data, mode="L") 
    try:
        img.save(os.path.join(output_dir_bmp, f"slice_{i:03d}.bmp"))
        print(f"Saved slice {i} as BMP")
    except Exception as e:
        print(f"Error saving BMP slice {i}: {e}")


output_dir_tiff = rf"D:\Master_thesis\simulation\Porespy\Porespy_tiff"  
if not os.path.exists(output_dir_tiff):
    os.makedirs(output_dir_tiff)


for i in range(grid.shape[2]):
    try:
        img_data = (grid[:, :, i] * 255).astype(np.uint8)  
        img = Image.fromarray(img_data, mode="L")
        img.save(os.path.join(output_dir_tiff, f"slice_{i:03d}.tiff"))
        print(f"Saved slice {i} as TIFF")
        
    except Exception as e:
        print(f"Error saving TIFF slice {i}: {e}")



fiber_labels = fiber_labels.astype(np.int32)  
save_path = rf"D:\Master_thesis\simulation\Porespy\labeled_fibers_split.mat"

output_dir = os.path.dirname(save_path)
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

sio.savemat(save_path, {'fiber_labels': fiber_labels, 'fiber_areas': fiber_areas})
print(f"Balanced labeled fibers saved to {save_path}")
