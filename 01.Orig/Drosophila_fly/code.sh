 
cd ~/SIBE/data_download/Drosophila_fly

wget  https://zenodo.org/records/15016454/files/Drosophila_brain.zip?download=1
wget  -c https://zenodo.org/records/15016454/files/Annotation_Homologus_celltype.zip?download=1
wget -c https://zenodo.org/records/15016454/files/Plots_Data.zip?download=1

unzip Drosophila_brain.zip

ls

unzip -l Annotation_Homologus_celltype.zip
unzip -l Plots_Data.zip


unzip -p Annotation_Homologus_celltype.zip \
'Annotation/TrioBrain.integrated_slim_ISub_DF_labeled.rds' \
> TrioBrain.integrated_slim_ISub_DF_labeled.rds

unzip -p Plots_Data.zip \
'Plots_Data/TrioBrain.integrated_slim_labeled_final.rds' \
> TrioBrain.integrated_slim_labeled_final.rds

ls -lh TrioBrain.integrated_slim_labeled_final.rds


