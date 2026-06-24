from src.filtering_functions import *
sdf_file= "data/input/Ligs4DockZinc.sdf"

print("Read this library")
print("Number of Molecules: ", count_molecules(sdf_file) )

desc=LigDescriptors(sdf_file)

adme= ADMEfilter(sdf_file)

bbb=BBBfilter(sdf_file)

print(f"After ADME filter: {len(adme)}")
print(f"After BBB filter: {len(bbb)}")

save_sdf(adme,"data/output/ADMEfilterLigs.sdf")
save_sdf(bbb,"data/output/BBBfilterLigs.sdf")

print("Filtering completed successfully.")
