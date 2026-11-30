from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--source-dir",type=Path,required=True); ap.add_argument("--output",type=Path,required=True); a=ap.parse_args()
    dog=pd.read_csv(a.source_dir/"Dog_UMAP_Source_Data.tsv.gz",sep="	")
    human=pd.read_csv(a.source_dir/"Human_UMAP_Source_Data.tsv.gz",sep="	")
    dog=dog.assign(species="Dog",sample_id=dog.donor_id,group=dog.condition)
    human=human.assign(species="Human",sample_id=human.participant_id,group=human.disease_group)
    counts=pd.concat([dog.groupby(["species","sample_id","group","display_level1"],observed=True).size().rename("cell_count").reset_index(),
                      human.groupby(["species","sample_id","group","display_level1"],observed=True).size().rename("cell_count").reset_index()],ignore_index=True)
    counts["unit_total"]=counts.groupby(["species","sample_id","group"])["cell_count"].transform("sum")
    counts["proportion"]=counts.cell_count/counts.unit_total
    a.output.parent.mkdir(parents=True,exist_ok=True); counts.to_csv(a.output,sep="	",index=False,float_format="%.12g")

if __name__ == "__main__": main()
