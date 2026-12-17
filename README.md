assign cell type based on xlsx file (--db), sheet (--cf), and transcription normalization assay (--assay). Markers should be located in db subfolder.

--class_split: option to iteratively split specific class column into its subclass components. 
--overwrite: overwrite "cell_type" and "cell_type2" output added to .rds file. 
  
Example run:  
  
cte4so.R --rds RDS_FILE --db XLSX_FILE --assay SCT --cf Yao_et_al_mouse_format --sheet MARKER_SHEET  --class_split TRUE --overwrite TRUE. 
