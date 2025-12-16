import streamlit as st
from mongoengine import connect, disconnect
import pandas as pd
from itertools import cycle
from mongo_models.mongo_schema_models import GenomeAssignment, Abundance, Assignment, Query_obj, Sample, Sequence
from mongo_models.utils import (
    build_wide_table, upload_sequences_in_tsv, assign_all_unknown, query_assigned,
    update_primary_assignments_parallell, identify_ends_aux
)
from mongo_models.mongo_reference_assigners_models import (
    Assigner_Chloroplast, Assigner_Water, Assigner_miRNA,
    Assigner_SusScrofa, Assigner_Spikein, Assigner_rRNA,
    Assigner_tRNA, Assigner_yRNA
)
import os
import tempfile
import plotly.express as px
from mongo_models.utils import identify_ends_aux
from mongo_models.utils import query_assigned, update_primary_assignments_parallell
import subprocess
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import date
from pathos.multiprocessing import ProcessingPool
from itertools import repeat
from Bio import SeqIO
import pysam
from pybedtools import BedTool

st.set_page_config(page_title="Sequence Processing", layout="wide")
st.title("Sequence Assignment")

# --- Color Mapping (No translation needed) ---
color_discrete_map_types = {
    'rRNA' : '#96C291',
    'tRNA' : '#FFDBAA',
    'yRNA' : '#FFB7B7',
    'miRNA': '#8CC0DE',

    'rRNALike' : '#b4d3b0',
    'tRNALike' : '#fff0db',
    'yRNALike' : '#ffd1d1',
    'miRNALike': '#acd1e7',

    'chloroplastLike': '#dbdfe1',
    'chloroplast': '#dbdfe1',
    'h2o': '#dbdfe1',
    'water': '#dbdfe1',
    'spikein': '#dbdfe1',
    'spikeinLike': '#dbdfe1',

    'protein_coding': '#8CC0DE',
    'pseudogene' : '#FFD9C0',
    'lncRNA': '#86BCB6',
    'Unknown': '#F4EEEE',
    'None': '#F4EEEE',
    'other': '#F4EEEE',
    'Other' : '#F4EEEE'
}

# --- Species Dictionary (No translation needed) ---
SPECIES_DICT = {
    'human': {
        "fna_path": os.getcwd() + f'/assignment/genomes/human/human.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/human/human.gtf'
    },
    'bos_taurus' : {
        "fna_path": os.getcwd() + f'/assignment/genomes/bos_taurus/bos_taurus.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/bos_taurus/bos_taurus.gtf'
    },
    'arabidopsis': {
        "fna_path": os.getcwd() + f'/assignment/genomes/arabidopsis/arabidopsis.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/arabidopsis/arabidopsis.gtf'
    },
    'vitis_vinifera': {
        "fna_path": os.getcwd() + f'/assignment/genomes/vitis_vinifera/vitis_vinifera.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/vitis_vinifera/vitis_vinifera.gtf'
    },
    'gossyplum_raimondii': {
        "fna_path": os.getcwd() + f'/assignment/genomes/gossyplum_raimondii/gossyplum_raimondii.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/gossyplum_raimondii/gossyplum_raimondii.gtf'
    },
    'oryza_sativa': {
        "fna_path": os.getcwd() + f'/assignment/genomes/oryza_sativa/oryza_sativa.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/oryza_sativa/oryza_sativa.gtf'
    },
    'zea_mays': {
        "fna_path": os.getcwd() + f'/assignment/genomes/zea_mays/zea_mays.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/zea_mays/zea_mays.gtf'
    },
    'nicotiana_tabacum': {
        "fna_path": os.getcwd() + f'/assignment/genomes/nicotiana_tabacum/nicotiana_tabacum.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/nicotiana_tabacum/nicotiana_tabacum.gtf'
    },
    'solanum_lycopersicum': {
        "fna_path": os.getcwd() + f'/assignment/genomes/solanum_lycopersicum/solanum_lycopersicum.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/solanum_lycopersicum/solanum_lycopersicum.gtf'
    },
    'glycine_max': {
        "fna_path": os.getcwd() + f'/assignment/genomes/glycine_max/glycine_max.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/glycine_max/glycine_max.gtf'
    },
    'populus_trichocarpa': {
        "fna_path": os.getcwd() + f'/assignment/genomes/populus_trichocarpa/populus_trichocarpa.fna',
        "gtf_path": os.getcwd() + f'/assignment/genomes/populus_trichocarpa/populus_trichocarpa.gtf'
    },
}

AA_REFERENCE  = {
'A' : 'Ala' ,
'C' :'Cys', 
'G' :'Gly', 
'H' :'His', 
'I' :'Ile', 
'L' :'Leu', 
'M' :'Met', 
'P' :'Pro', 
'S' :'Ser', 
'T' :'Thr', 
'V' :'Val', 
'D' :'Asp', 
'E' :'Glu', 
'F' :'Phe', 
'K' :'Lys', 
'N' :'Asn', 
'Q' :'Gln', 
'R' :'Arg',
'W' :'Trp', 
'Y' :'Tyr',
'X' : 'Unk',
'Z' : 'Glx',
'B' : 'Asx',
'U' : 'Sec',
'J' : 'Xle'}

# Clari smartseq
color_sequence = ['#96C291','#FFDBAA','#FFB7B7','#CCEEBC','#FFD9C0','#86BCB6','#F1CE63','#8CC0DE','#86BCB6','#CE5A67','#FF9D9A','#79706E','#BAB0AC','#D37295','#B07AA1','#FABFD2','#B07AA1','#D4A6C8','#9D7660','#D7B5A6']

# Assign based on the chosen palette to maintain continuity between charts
color_rRNA_map = ['rRNA_5S' , 'rRNA_5.8S' , 'rRNA_18S', 'rRNA_28S']
color_tRNA_map = ['Glu','Gly', 'Val', 'Ala','Asp','Cys','Pro','Arg', 'His','Ile', 'Leu', 'Met', 'Ser', 'Thr','Phe','Lys','Asn','Gln','Trp','Tyr','Unk','Glx','Asx','Sec','Xle']
for trna, color in zip(color_tRNA_map, cycle(color_sequence)):
    color_discrete_map_types[trna] = color

for trna, color in zip(color_rRNA_map, cycle(color_sequence)):
    color_discrete_map_types[trna] = color

# Main Tabs
tabs = st.tabs([
    "Connect to DB", 
    "Select Samples", 
    "Upload Sequences", 
    "Assign Automatically",
    "Manual Assignment with Internal References", 
    "Manual Assignment with Genomes"
])

# --- Function Definitions ---

def genomes_assignments(selected_genomes):
    for SPECIE_TO_ALIGN in selected_genomes:
        st.info(f"**Assigning with genome: {SPECIE_TO_ALIGN}**")
        Path("BOWTIE").mkdir(exist_ok=True)
        Path("./BOWTIE/BOWTIE_RESULTS").mkdir(exist_ok=True)
        Path("./BOWTIE/BOWTIE_INDEXS").mkdir(exist_ok=True)
        Path(f"./BOWTIE/BOWTIE_RESULTS/{SPECIE_TO_ALIGN}").mkdir(exist_ok=True)
        Path(f"./BOWTIE/BOWTIE_INDEXS/{SPECIE_TO_ALIGN}").mkdir(exist_ok=True)

        SPECIE_DIC = SPECIES_DICT[SPECIE_TO_ALIGN]

        query_result = Query_obj(Sequence.objects(primary_assignment = 'None'))
        st.info(f'Aligning with {SPECIE_DIC["fna_path"]} {len(query_result)} sequences in {query_result}')

        tmp_folder = tempfile.TemporaryDirectory().name
        Path(tmp_folder).mkdir(exist_ok=True)

        fasta_name = f'{tmp_folder}/sequences_to_align.fasta'
        with open(fasta_name, 'w') as file:
            for entry in query_result.data:
                file.write(f'>{entry.id}\n{entry.seq}\n')

        query_result = None

        currdir = os.getcwd()
        BOWTIE_RESULTS_FOLDER = currdir + "/BOWTIE/BOWTIE_RESULTS"
        BOWTIE_INDEX_FOLDERS = currdir + f"/BOWTIE/BOWTIE_INDEXS/{SPECIE_TO_ALIGN}"

        exists_index = len(list(Path(BOWTIE_INDEX_FOLDERS).glob(f"{SPECIE_TO_ALIGN}.*"))) > 1

        if not exists_index:
            os.chdir(BOWTIE_INDEX_FOLDERS)

            try:
                st.info(f"Building Bowtie index for {SPECIE_TO_ALIGN}...")
                subprocess.run(
                        ["bowtie2-build", SPECIE_DIC['fna_path'], f"{SPECIE_TO_ALIGN}"],
                        check=True
                    )
                st.success("Index built successfully.")
            except subprocess.CalledProcessError as e:
                st.error(f"Error building the index: {e}")
                os.chdir(currdir)
                raise

            os.chdir(currdir)

        st.info(f"Starting alignment with Bowtie2...")
        os.chdir(BOWTIE_INDEX_FOLDERS)
        sam_file = f'{BOWTIE_RESULTS_FOLDER}/{SPECIE_TO_ALIGN}/ali_{SPECIE_TO_ALIGN}.sam'
        subprocess.run(['bowtie2', '-p', '10', '--very-sensitive-local', '-x', 
                            f"{SPECIE_TO_ALIGN}", '-f', fasta_name, '-S', sam_file])
        os.chdir(currdir)
        st.info(f'Alignment complete. Check {sam_file}')

        filter_dict = {
                'insertion' : 0, #1 insertions 
                'deletion' : 0 ,# 2 deletion
                'skip' : 0, # 3 skip
                'soft_end' : False, #4 soft clip
                'soft_beg': False, #4 soft clip
            }

        from mongo_models.mongo_schema_models import GenomeAssignment
        from mongo_models.genome_utils import filter_cigar_dict, extract_read_features_dict

        st.info(f'Processing SAM file: {sam_file}')
        with pysam.Samfile(sam_file, "r") as samfile: # Changed "rb" to "r" if file is plain SAM
            alignments_to_upload = []
            st.info(f'Samfile found. Parsing {sam_file}')

            for read in sorted(samfile.fetch(), key=lambda r: (r.reference_start, r.query_name, -r.mapping_quality)):
                if read.is_mapped and read.header and not read.is_qcfail:
                    if filter_cigar_dict(read.cigar, filter_dict):
                        read_dict = extract_read_features_dict(read)
                        read_dict['genome_name'] = SPECIE_TO_ALIGN
                        valid_fields = GenomeAssignment._fields.keys()
                        filtered_dict = {key: value for key, value in read_dict.items() if key in valid_fields}
                        existing_assignment = GenomeAssignment.objects(**filtered_dict).first()

                        if existing_assignment:
                            # print(read_dict) # REMOVED PRINT
                            # print("The alignment already exists, skipping save.") # REMOVED PRINT
                            pass
                        else:
                            alignments_to_upload.append(GenomeAssignment(**(read_dict)))

            st.info(f'Done: {len(alignments_to_upload)} alignments to upload')
            if len(alignments_to_upload) > 0:
                # st.info(alignments_to_upload[0].to_json()) # REMOVED PRINT
                # Upload to the DB
                st.info('Uploading alignments to DB...')
                for alignment in alignments_to_upload:
                    alignment.save()

            st.info('Upload complete.')

        alignments_to_upload = 0


        from mongo_models.mongo_schema_models import GenomeAssignment

        st.info(f"Updating primary assignments for newly aligned sequences...")
            # Aligned, unassigned sequences
        query = GenomeAlignment.objects(genome_name=SPECIE_TO_ALIGN).order_by('sequence').only('sequence')

        sequences = [q.sequence for q in query]
        aligned = Query_obj(sequences)

        try:
            pipeline = [
                {"$lookup" : 
                    {"from" : "sequences",
                    "localField":"sequence",
                    "foreignField" : "_id",
                    "as": "join"},
                },
                {"$set" :
                    {"seq": "$join.seq",
                    "_id" : {"$first": "$join._id"}}
                }
                ]
            query = Assignment.objects().aggregate(pipeline)
            assigned = Query_obj(query)

            aligned_not_assigned = aligned - assigned
        except AttributeError:
            aligned_not_assigned = aligned

        # REMOVED MULTIPLE DEBUGGING PRINTS HERE

        alis = GenomeAssignment.objects(sequence__in = aligned_not_assigned.get_ids()).order_by('sequence')
        beds = [ali.get_bed_string() for ali in alis]
        bedfile = '\n'.join(beds)

        query_bedfile = BedTool(bedfile, from_string=True)
        query_bedfile.saveas(f'{tmp_folder}/query.bed')
        st.info(f"Created query bedfile, lines: {len(query_bedfile)}")
        st.info(f"Query bedfile location: {f'{tmp_folder}/query.bed'}")
                            
        valid_fields = GenomeAssignment.get_fields()

        st.info("Intersecting with reference GTF/GFF...")

        reference_GTF = BedTool(SPECIE_DIC["gtf_path"])
        intersection = query_bedfile.intersect(reference_GTF, wb=True)
        intersection.saveas(f'{tmp_folder}/intersersection.bed')

        st.info(f"Intersection complete. Found {len(intersection)} records.")
        st.info(f"Intersection file location: {tmp_folder}/intersersection.bed")
        st.info("Uploading intersections to DB...")

        st.info(f"Processing intersection file: {tmp_folder}/intersersection.bed")


        from mongo_models.genome_utils import clean_dict, extract_attributes_from_intersection_result, get_subnames_references

        if len(intersection) > 0:
            # REMOVED DEBUGGING PRINTS
            c = 0
            for line in intersection:
                sequence_id, attributes = extract_attributes_from_intersection_result(line)
                try:
                        # Name
                    original_attributes = attributes
                    if 'gene_name' in attributes:
                        attributes['name'] = attributes['gene_name']
                    else:
                        attributes['name'] = attributes['gene_id']

                        # For human/bos taurus
                    if SPECIE_TO_ALIGN == 'human' or SPECIE_TO_ALIGN == 'bos_taurus':
                        if 'gene_type' in attributes: # Only for human
                            if attributes['gene_type'] in ['rRNA', 'tRNA']:
                                continue
                            attributes['type'] = attributes['gene_type']

                        elif 'gene_biotype' in attributes:
                            if attributes['gene_biotype'] in ['rRNA', 'tRNA']:
                                continue
                            attributes['type'] = attributes['gene_biotype']
                        else:
                            continue

                            ## Special case: Human tRNA
                        if 'type' in attributes:
                            if attributes['type'] == 'tRNA':
                                letter= attributes['name'][2]
                                if letter in AA_REFERENCE.keys():
                                    attributes['name'] = AA_REFERENCE[letter]
                                
                    else:
                        if 'product' in attributes:  
                                ## Special case: Plant tRNA - rRNA
                            if 'transcript_biotype' in attributes: # Manual filter for tRNA and rRNA names
                                attributes['type'] = attributes['transcript_biotype']
                                if attributes['transcript_biotype'] == 'rRNA':
                                    if SPECIE_TO_ALIGN == 'arabidopsis':
                                        attributes['name'] = f"rRNA_{attributes['product'].split('_')[0]}"
                                    else:
                                        attributes['name'] = f"rRNA_{attributes['product'].split('_')[0]}_{SPECIE_TO_ALIGN.replace('-', '.')}"

                                    
                                if attributes['transcript_biotype'] == 'tRNA':
                                    if SPECIE_TO_ALIGN == 'arabidopsis':
                                        attributes['name'] = attributes['product'].split('-')[-1]
                                    else:
                                        attributes['name'] = attributes['product'].split('-')[-1] + "_" + SPECIE_TO_ALIGN.replace('-', '.')

                            else: # Everything else, mRNA, proteins
                                attributes['name'] = attributes['product'] 
                                if attributes['gbkey'] == 'CDS': 
                                    continue
                                attributes['type'] = attributes['gbkey'] 
                        else:
                            continue
                            if 'transcript_biotype' in attributes:
                                attributes['name'] = attributes['name']
                                attributes['type'] = attributes['transcript_biotype']
                            else:
                                # st.info(attributes) # REMOVED PRINT
                                attributes['name'] = attributes['name']
                                attributes['type'] = attributes['gene_biotype']
                            
                            
                        # Other

                    attributes['organism'] = SPECIE_TO_ALIGN
                    attributes['sequence'] = sequence_id 

                        # THIS DELETES ALL FIELDS THAT ARE NOT IN THE DATABASE
                    attributes = clean_dict(attributes, valid_fields)

                        # Push
                    # print(attributes) # REMOVED PRINT
                    existing_assignment = GenomeAssignment.objects(**attributes).first()
                    if existing_assignment:
                        # print("The document already exists, skipping save.") # REMOVED PRINT
                        pass
                    else:
                        assignment = GenomeAssignment(**attributes)
                        c = c + 1
                        assignment.save()

                except Exception as e:
                    st.error(f'Error in parsing GTF : \n {original_attributes=}, \n {attributes=}, \n {e}')
                    # raise e # REMOVED RAISE FOR PRODUCTION/UI SAFETY

        st.info(f"Done. Uploaded {c} new assignments.")

        query = query_assigned()
        update_primary_assignments_parallell(query)

def our_references_assignment(aligners, STRICT_MODE):
    sample_names = [sample.name for sample in Sample.objects()]
    if not sample_names:
        st.warning("No samples available in the database. Please load samples from the previous tab first.")
    else:
        try:
            filtered_samples = Sample.objects()

            # st.info(f"Performing assignments for {len(filtered_samples)} sample(s)...") # REMOVED PRINT
            assign_all_unknown(filtered_samples, STRICT_MODE, aligners)

            assignments_objects = Assignment.objects(
                    fragment="Unknown",
                    type__in=list(aligners.keys())
                )

            st.info(f"Updating fragment ends for {len(assignments_objects)} assignments...")

            for obj in assignments_objects:
                obj.fragment = identify_ends_aux(obj)
                obj.save()

            query = query_assigned()

            st.info(f"Updating primary assignments for {len(query)} sequences...")

            update_primary_assignments_parallell(query)

            st.success("Assignments completed successfully.")
        except Exception as e:
            st.error(f"Error during assignments: {e}")

def visualize_database(selected_samples):
    try:
        sequences = Sequence.objects()

        if sequences:
            assignment_df = build_wide_table(Query_obj(sequences))
            assignment_df = assignment_df[assignment_df["sample"].isin(selected_samples)]

            st.subheader("Distribution by RNA Biotype (General)")
            bar_gen_2 = px.histogram(
                            assignment_df,
                            x="sample",
                            y="percent",
                            color="type",
                            color_discrete_map=color_discrete_map_types,
                            color_discrete_sequence=color_sequence,
                            barnorm='percent',
                            title="RNA Biotype Distribution by Sample"
                        )
            bar_gen_2 = bar_gen_2.update_xaxes(categoryorder="category ascending")
            st.plotly_chart(bar_gen_2, use_container_width=True)

            st.subheader("Distribution by Primary Assignment (Specific)")
            colors = {
                                name: color
                                for name, color in zip(
                                    assignment_df.sort_values("percent", ascending=False).primary_assignment.unique(),
                                    cycle(color_sequence),
                                )
                            }
            bar_gen_1 = px.histogram(
                            assignment_df,
                            x="sample",
                            y="percent",
                            color="primary_assignment",
                            color_discrete_map=color_discrete_map_types,
                            color_discrete_sequence=color_sequence,
                            barnorm='percent',
                            title="Primary Assignment Distribution by Sample"
                        )
            bar_gen_1 = bar_gen_1.update_xaxes(categoryorder="category ascending")
            st.plotly_chart(bar_gen_1, use_container_width=True)

        else:
            st.info("No assignment data found in the database.")
    except Exception as e:
        st.error(f"Error retrieving or visualizing assignments: {e}")

# --- TAB 1: Connect to the Database ---
with tabs[0]:
    st.header("Database Connection")
    DATABASE_NAME = st.text_input("Database Name", "DB_TEST")
    PORT = st.number_input("Port", value=27017)
    st.markdown("""
    **NOTE**: If the database does not exist, **it will be created.**
    """)
    if st.button("Connect to Database", use_container_width=True):
        disconnect(alias='minerva')
        # IMPORTANT: Connection must handle authentication if required (username/password)
        st.session_state['client'] = connect(alias='minerva', db=DATABASE_NAME, port=PORT)
        st.success("Connection established with the database.")


    if "client" in st.session_state:
        samples = Sample.objects()
        sample_names = [sample.name for sample in samples]

        if sample_names:
            st.subheader("Database Distribution")
            selected_samples = st.multiselect(
                "Select samples:",
                options=sample_names,
                default=sample_names
            )
            if st.button("Show DB Distribution", use_container_width=True):
                visualize_database(selected_samples)


# --- TAB 2: Select Samples from TSV ---
with tabs[1]:
    st.header("Select Samples")
    #TSV_FILE_PATH = st.text_input("TSV File Path", "./arabidopsis.tsv") # Replaced with static default from previous code
    TSV_FILE_PATH = "./samples_to_upload.tsv"
    
    selected_samples_to_upload = []

    try:
        
        df_tsv = pd.read_csv(TSV_FILE_PATH, sep='\t')
        st.session_state['df_tsv'] = df_tsv

        
        for sp in df_tsv["organism"].unique():
            st.subheader(sp)
            df_show = df_tsv[df_tsv["organism"]==sp][["fastq_name", "name", "sample_type", "raw_reads", "organism"]]
            st.dataframe(df_show, use_container_width=True)

            option = st.multiselect(
                f"Select samples for DB creation ({sp}):",
                options=df_show["name"],
                key=f"select_{sp}"
            )
            selected_samples_to_upload = selected_samples_to_upload + option

        st.text(f"Selected samples: {selected_samples_to_upload}")

    except Exception as e:
        st.error(f"Error loading TSV file: {e}. Please ensure the file exists at {TSV_FILE_PATH}")


    if "df_tsv" in st.session_state and len(st.session_state['df_tsv']) > 0:
        if st.button("Confirm Selected Samples", use_container_width=True):
            st.session_state['selected_samples_to_upload'] = selected_samples_to_upload
            st.success(f"{len(selected_samples_to_upload)} sample(s) selected.")
    else:
        st.warning("No samples available in the TSV file.")
    

# --- TAB 3: Upload Sequences to DB ---
with tabs[2]:
    st.header("Upload Sequences to DB")

    if "df_tsv" in st.session_state and "client" in st.session_state and 'selected_samples_to_upload' in st.session_state and len(st.session_state['selected_samples_to_upload']) > 0:
        
        selected_samples_list = st.session_state['selected_samples_to_upload']
        df_tsv = st.session_state['df_tsv']
        df_tsv = df_tsv[df_tsv["name"].isin(selected_samples_list)].drop('sample_type', axis=1)
        st.session_state['df_tsv_filtered'] = df_tsv # Store the filtered DF

        st.dataframe(df_tsv)

        if st.button("Process and Upload Samples", use_container_width=True):
            try:
                progress_bar = st.progress(0)
                status_text = st.empty()
                output_area = st.empty()

                total_rows = len(df_tsv)
                processed_data = []

                for i, (_, row) in enumerate(df_tsv.iterrows(), start=1):
                    sample_name = row['name']
                    sample_dict = row.to_dict()
                    sample_tsv_file = sample_dict.pop('sample_tsv', None)

                    if Sample.objects(name=sample_name):
                        status_text.warning(f"Sample '{sample_name}' already exists in the database. Skipping.")
                    else:
                        sample = Sample(**sample_dict)
                        sample.save()
                        status_text.info(f"Processing and uploading sample '{sample_name}'...")
                        upload_sequences_in_tsv(sample_tsv_file, sample)
                        processed_data.append(sample_dict)

                        output_area.write(f"Sample processed: {sample_dict}")
                    progress_bar.progress(i / total_rows)

                st.success("Sample processing and upload complete.")
                st.session_state['processed_data'] = processed_data
                status_text.empty()
            except Exception as e:
                st.error(f"Error during sample processing: {e}")
    else:
        st.warning("You must be connected to the DB, load the TSV file, and confirm samples in the previous tabs.")


# --- TAB 4: Assign Automatically ---
with tabs[3]:

    st.header("Automatic Assignment")
    if "client" in st.session_state:
        
        st.subheader("Select the model type to assign:")

        model_type = st.radio("Model", options=["human", "bos_taurus", "arabidopsis", "plants"], index=0)

        if st.button("Start Automatic Assignment", use_container_width=True):

            st.info("Starting assignments...")
            if model_type == "human":
                selected_genomes_auto = ["human"]
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, True)
                genomes_assignments(selected_genomes_auto)
                st.success("Automatic assignment for Human Model complete.")

            elif model_type == "bos_taurus":
                selected_genomes_auto = ["bos_taurus"]
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, True)
                genomes_assignments(selected_genomes_auto)
                st.success("Automatic assignment for Bos Taurus Model complete.")

            elif model_type == "arabidopsis":
                selected_genomes_auto = ["arabidopsis"]
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                # Perfect assignment with internal references (Strict Mode)
                our_references_assignment(assigner_options, True)
                st.success(f"Done: Strict assignment with internal references. [{assigner_options.keys()}]")

                # Subtract water/blank
                assigner_options = {'water': Assigner_Water}
                our_references_assignment(assigner_options, True)
                st.success(f"Done: Water/Blank subtraction. [{assigner_options.keys()}]")

                # Genome assignment
                genomes_assignments(selected_genomes_auto)
                st.success(f"Done: Genome assignment. [{selected_genomes_auto}]")

                # Like assignment (Non-Strict)
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, False)
                st.success(f"Done: Non-strict assignment (rRNA, tRNA, and mRNA Like). [{assigner_options.keys()}]")

            elif model_type == "plants":
                # Strict assignment with internal references
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, True)
                st.success(f"Done: Strict assignment with internal references. [{assigner_options.keys()}]")

                # Arabidopsis genome assignment
                genomes_assignments(["arabidopsis"])
                st.success("Done: Arabidopsis genome assignment")

                # Subtract water/blank
                assigner_options = {'water': Assigner_Water}
                our_references_assignment(assigner_options, True)
                st.success(f"Done: Water/Blank subtraction. [{assigner_options.keys()}]")

                # NCBI tRNA and rRNA assignment
                assigner_options = {
                    'rRNA_NCBI': Assigner_rRNA,
                    'tRNA_NCBI': Assigner_tRNA,
                }
                our_references_assignment(assigner_options, True)
                st.success(f"Done: NCBI tRNA and rRNA assignment. [{assigner_options.keys()}]")

                # Plant genomes assignment
                selected_genomes_auto = list(SPECIES_DICT.keys())[3:]
                genomes_assignments(selected_genomes_auto)
                st.success("Done: Plant genomes assignment")

                # Like assignment (Non-Strict)
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, False)
                st.success(f"Done: Non-strict assignment (rRNA, tRNA, and mRNA Like). [{assigner_options.keys()}]")

            else:
                st.error("No assigner model was correctly selected.")
            st.success("Automatic assignment finished!")
    else:
        st.warning("Please connect to your database first.")


# --- TAB 5: Manual Assignment with Internal References ---
with tabs[4]:
    st.header("Manual Assignment with Internal References")
    if "client" in st.session_state:
        samples = Sample.objects()
        sample_names = [sample.name for sample in samples]

        if not sample_names:
            st.warning("No samples available in the database. Please load samples from the previous tab first.")
        else:
            selected_samples = st.multiselect(
                "Select samples for assignment:",
                options=sample_names,
                default=sample_names
            )

            st.subheader("Configure Assigners")
            assigner_options = {
                'rRNA': Assigner_rRNA,
                'tRNA': Assigner_tRNA,
                'rRNA_NCBI': Assigner_rRNA,
                'tRNA_NCBI': Assigner_tRNA,
                'yRNA': Assigner_yRNA,
                'miRNA': Assigner_miRNA,
                'chloroplast': Assigner_Chloroplast,
                'water': Assigner_Water,
                'h2o': Assigner_Water
            }
            selected_assigners = st.multiselect(
                "Select assigners to use:",
                options=list(assigner_options.keys()),
                default=['rRNA', 'tRNA', 'miRNA']
            )

            STRICT_MODE = st.checkbox("Strict Mode", value=True)

            if st.button("Assign Samples", use_container_width=True):
                if not selected_samples:
                    st.warning("Select at least one sample to assign.")
                elif not selected_assigners:
                    st.warning("Select at least one assigner.")
                else:
                    try:
                        aligners = {key: assigner_options[key] for key in selected_assigners}
                        filtered_samples = Sample.objects(name__in=selected_samples)

                        st.info(f"Performing assignments for {len(filtered_samples)} sample(s)...")
                        assign_all_unknown(filtered_samples, STRICT_MODE, aligners)

                        assignments_objects = Assignment.objects(
                            fragment="Unknown",
                            type__in=list(aligners.keys())
                        )

                        st.info(f"Updating fragment ends for {len(assignments_objects)} assignments...")

                        for obj in assignments_objects:
                            obj.fragment = identify_ends_aux(obj)
                            obj.save()

                        query = query_assigned()

                        st.info(f"Updating primary assignments for {len(query)} sequences...")

                        update_primary_assignments_parallell(query)

                        st.success("Assignments completed successfully.")
                    except Exception as e:
                        st.error(f"Error during assignments: {e}")

            st.subheader("Database Distribution")
            if st.button("Show DB Chart", use_container_width=True):
                visualize_database(selected_samples)
    else:
        st.warning("Please connect to your database first.")

# --- TAB 6: Manual Assignment with Genomes ---
with tabs[5]:
    st.header("Manual Assignment with Genomes")
    if "client" in st.session_state:
        selected_genomes = st.multiselect(
                    "Select genomes you wish to assign with:",
                    options=list(SPECIES_DICT.keys())
                )
        st.text(f"Selected genomes: {selected_genomes}")

        if st.button("Assign with Selected Genomes", use_container_width=True):
            if not selected_genomes:
                 st.warning("Please select at least one genome.")
            else:
                 genomes_assignments(selected_genomes)
                 st.success("Genome assignments finished successfully!")
    else:
        st.warning("Please connect to your database first.")
