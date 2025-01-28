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

st.set_page_config(page_title="Procesamiento de Secuencias", layout="wide")
st.title("Asignación de secuencias")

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
    'pseudogene' :  '#FFD9C0',
    'lncRNA': '#86BCB6',
    'Unknown': '#F4EEEE',
    'None': '#F4EEEE',
    'other': '#F4EEEE',
    'Other' : '#F4EEEE'
}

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
'A' : 'Ala'	,
'C'	:'Cys',	
'G'	:'Gly',	
'H'	:'His',	
'I'	:'Ile',	
'L'	:'Leu',	
'M'	:'Met',	
'P'	:'Pro',	
'S'	:'Ser',	
'T'	:'Thr',	
'V'	:'Val',	
'D'	:'Asp',	
'E'	:'Glu',	
'F'	:'Phe',	
'K'	:'Lys',	
'N'	:'Asn',	
'Q'	:'Gln',	
'R'	:'Arg',
'W'	:'Trp',	
'Y'	:'Tyr',
'X' : 'Unk',
'Z' : 'Glx',
'B' : 'Asx',
'U' : 'Sec',
'J' : 'Xle'}

# Clari smartseq
color_sequence = ['#96C291','#FFDBAA','#FFB7B7','#CCEEBC','#FFD9C0','#86BCB6','#F1CE63','#8CC0DE','#86BCB6','#CE5A67','#FF9D9A','#79706E','#BAB0AC','#D37295','#B07AA1','#FABFD2','#B07AA1','#D4A6C8','#9D7660','#D7B5A6']

# Asignamos segun la paleta elegida para mantener continuidad entre graficos
color_rRNA_map = ['rRNA_5S' , 'rRNA_5.8S' , 'rRNA_18S', 'rRNA_28S']
color_tRNA_map = [	'Glu','Gly', 'Val', 'Ala','Asp','Cys','Pro','Arg', 'His','Ile',	'Leu',	'Met',	'Ser',	'Thr','Phe','Lys','Asn','Gln','Trp','Tyr','Unk','Glx','Asx','Sec','Xle']
for trna, color in zip(color_tRNA_map, cycle(color_sequence)):
    color_discrete_map_types[trna] = color

for trna, color in zip(color_rRNA_map, cycle(color_sequence)):
    color_discrete_map_types[trna] = color

# Pestañas principales
tabs = st.tabs([
    "Conectarse a la BD", 
    "Seleccionar muestras", 
    "Cargar secuencias", 
    "Asignar automáticamente",
    "Asignar manualmente con Referencias Internas", 
    "Asignar manualmente con Genomas"
])

def genomes_assignments(selected_genomes):
    for SPECIE_TO_ALIGN in selected_genomes:
        st.info(f"**Asignando con el genoma: {SPECIE_TO_ALIGN}**")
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
                subprocess.run(
                        ["bowtie2-build", SPECIE_DIC['fna_path'], f"{SPECIE_TO_ALIGN}"],
                        check=True
                    )
            except subprocess.CalledProcessError as e:
                st.error(f"Error al construir el índice: {e}")
                os.chdir(currdir)
                raise

            os.chdir(currdir)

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

        from mongo_models.mongo_schema_models import GenomeAlignment
        from mongo_models.genome_utils import filter_cigar_dict, extract_read_features_dict

        with pysam.Samfile(sam_file, "rb") as samfile:
            alignments_to_upload = []
            st.info(f'Samfile found. Parsing {sam_file}')

            for read in sorted(samfile.fetch(), key=lambda r: (r.reference_start, r.query_name, -r.mapping_quality)):
                    #st.info(read)
                if read.is_mapped and read.header and not read.is_qcfail:
                        #(NM <= 1)
                        #num_mismatches = read.get_tag('NM')
                        #if num_mismatches > 0:
                        #    continue
                    if filter_cigar_dict(read.cigar, filter_dict):
                        read_dict = extract_read_features_dict(read)
                        read_dict['genome_name'] = SPECIE_TO_ALIGN
                        valid_fields = GenomeAssignment._fields.keys()
                        filtered_dict = {key: value for key, value in read_dict.items() if key in valid_fields}
                        existing_assignment = GenomeAssignment.objects(**filtered_dict).first()

                        if existing_assignment:
                            print(read_dict)
                            print("El alignments_to_upload ya existe, no se guardará de nuevo.")
                        else:
                            alignments_to_upload.append(GenomeAlignment(**(read_dict)))

            st.info(f'Done: {len(alignments_to_upload)} alignments to upload')
            if len(alignments_to_upload) > 0:
                st.info(alignments_to_upload[0].to_json())
                # Upload to the DB
            st.info('Uploading to DB')
            for alignment in alignments_to_upload:
                alignment.save()

            st.info('Done')

        alignments_to_upload = 0


        from mongo_models.mongo_schema_models import GenomeAlignment

        st.info(f"Only assigning sequences wihout current assignments")
            # Secuencias alineadas, no asignadas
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

        st.info(f'results:')
        st.info(f'{aligned=} {aligned}')
        st.info(f'{assigned=} {assigned}')
        st.info(f'{aligned_not_assigned=} {aligned_not_assigned}')

        st.info(aligned.data[0])
        st.info(assigned.data[0])
        st.info(aligned_not_assigned.data[0])

        alis = GenomeAlignment.objects(sequence__in = aligned_not_assigned.get_ids()).order_by('sequence')
        beds = [ali.get_bed_string() for ali in alis]
        bedfile = '\n'.join(beds)

        query_bedfile = BedTool(bedfile, from_string=True)
        query_bedfile.saveas(f'{tmp_folder}/query.bed')
        st.info(f"Created query bedfile, lines: {len(query_bedfile)}")
        st.info(f"Query bedfile, {f'{tmp_folder}/query.bed'}")
                        
        valid_fields = GenomeAssignment.get_fields()

        st.info("Intersecting with reference gtf")

        reference_GTF = BedTool(SPECIE_DIC["gtf_path"])
        intersection = query_bedfile.intersect(reference_GTF, wb=True)
        intersection.saveas(f'{tmp_folder}/intersersection.bed')

        st.info(f"Intersected with genome, found: {len(intersection)}")
        st.info(f"{tmp_folder}/intersersection.bed")
        st.info("Uploading to DB")

        st.info(f"{tmp_folder}/intersersection.bed")


            #planta arabidopsis - original humano


        from mongo_models.genome_utils import clean_dict, extract_attributes_from_intersection_result, get_subnames_references

        if len(intersection) > 0:
            st.info(f'First line of intersection file f{intersection[0]}')
            st.info(f'Possible attributes in first line{intersection[0][-1].split(";")}')
            sequence_id, attributes = extract_attributes_from_intersection_result(intersection[0])
            st.info(f'Extracting attributes : First result {attributes}')

            c = 0
                # TODO: Paralelizar / optimizar? Evitar duplicados?
            for line in intersection:
                sequence_id, attributes = extract_attributes_from_intersection_result(line)
                try:
                        # Name
                    original_attributes = attributes
                    if 'gene_name' in attributes:
                        attributes['name'] = attributes['gene_name']
                    else:
                        attributes['name'] = attributes['gene_id']

                        # For plants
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

                            ## Special case: TRNA humano
                        if 'type' in attributes:
                            if attributes['type'] == 'tRNA':
                                letter= attributes['name'][2]
                                if letter in AA_REFERENCE.keys():
                                    attributes['name'] = AA_REFERENCE[letter]
                                
                    else:
                        if 'product' in attributes: 
                                ## Special case: TRNA -RRNA plantas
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
                                st.info(attributes)
                                attributes['name'] = attributes['name']
                                attributes['type'] = attributes['gene_biotype']
                            
                            
                        # Other

                    attributes['organism'] = SPECIE_TO_ALIGN
                    attributes['sequence'] = sequence_id 

                        # THIS DELETES ALL FIELDS THAT ARE NOT IN THE DATABASE
                    attributes = clean_dict(attributes, valid_fields)

                        #attributes['type'] = attributes['type'] + "SalviaH"

                        # Push
                    print(attributes)
                    existing_assignment = GenomeAssignment.objects(**attributes).first()
                    if existing_assignment:
                        print("El documento ya existe, no se guardará de nuevo.")
                    else:
                        assignment = GenomeAssignment(**attributes)
                        c = c + 1
                        assignment.save()

                except Exception as e:
                    st.info(f'Error in parsing GTF : \n {original_attributes=}, \n {attributes=}, \n {e}')
                    raise e

        st.info(f"Done. Uploaded {c}")

        query = query_assigned()
        update_primary_assignments_parallell(query)

def our_references_assignment(aligners, STRICT_MODE):
    sample_names = [sample.name for sample in Sample.objects()]
    if not sample_names:
        st.warning("No hay muestras disponibles en la base de datos. Primero carga las muestras desde la pestaña anterior.")
    else:
        #st.subheader("Configurar Asignadores")

        try:
            #aligners = {key: assigner_options[key] for key in selected_assigners}
            filtered_samples = Sample.objects()#(name__in=selected_samples)

            #st.info(f"Realizando asignaciones para {len(filtered_samples)} muestra(s)...")
            assign_all_unknown(filtered_samples, STRICT_MODE, aligners)

            assignments_objects = Assignment.objects(
                    fragment="Unknown",
                    type__in=list(aligners.keys())
                )

            st.info(f"Actualizando extremos de {len(assignments_objects)} asignaciones...")

            for obj in assignments_objects:
                obj.fragment = identify_ends_aux(obj)
                obj.save()

            query = query_assigned()

            st.info(f"Actualizando asignaciones primarias de {len(query)} secuencias...")

            update_primary_assignments_parallell(query)

            st.success("Asignaciones completadas con éxito.")
        except Exception as e:
            st.error(f"Error durante las asignaciones: {e}")

def visualize_database(selected_samples):
    try:
        sequences = Sequence.objects()

        if sequences:
            assignment_df = build_wide_table(Query_obj(sequences))
            assignment_df = assignment_df[assignment_df["sample"].isin(selected_samples)]

            col1, col2 = st.columns(2)

            #with col1:
            bar_gen_2 = px.histogram(
                            assignment_df,
                            x="sample",
                            y="percent",
                            color="type",
                            color_discrete_map=color_discrete_map_types,
                            color_discrete_sequence=color_sequence,
                            barnorm='percent'
                        )
            bar_gen_2 = bar_gen_2.update_xaxes(categoryorder="category ascending")
            st.plotly_chart(bar_gen_2, use_container_width=True)

            #with col2:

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
                            barnorm='percent'
                        )
            bar_gen_1 = bar_gen_1.update_xaxes(categoryorder="category ascending")
            st.plotly_chart(bar_gen_1, use_container_width=True)

        else:
            st.info("No se encontraron datos de asignaciones en la base de datos.")
    except Exception as e:
        st.error(f"Error al recuperar o visualizar asignaciones: {e}")

# Pestaña 1: Conectar a la Base de Datos
with tabs[0]:
    st.header("Conexión a la Base de Datos")
    DATABASE_NAME = st.text_input("Nombre de la base de datos", "DB_TEST")
    PORT = st.number_input("Puerto", value=27017)
    st.markdown("""
    **NOTA**: Si la BD no existe, **la misma será creada.**
    """)
    if st.button("Conectar a la Base de Datos", use_container_width=True):
        disconnect(alias='minerva')
        st.session_state['client'] = connect(alias='minerva', db=DATABASE_NAME, port=PORT)
        st.success("Conexión establecida con la base de datos.")


    if "client" in st.session_state:
        samples = Sample.objects()
        sample_names = [sample.name for sample in samples]

        if not sample_names:
            pass
        else:
            st.subheader("Distribución de la base de datos")
            selected_samples = st.multiselect(
                "Selecciona las muestras:",
                options=sample_names,
                default=sample_names
            )
            if st.button("Mostrar distribución de la BD", use_container_width=True):
                visualize_database(selected_samples)


# Pestaña 2: Cargar muestras desde TSV
with tabs[1]:
    st.header("Seleccionar Muestras")
    #TSV_FILE_PATH = st.text_input("Ruta del archivo TSV", "./arabidopsis.tsv")
    TSV_FILE_PATH = "./samples_to_upload.tsv"

    #if st.button("Cargar Archivo TSV", use_container_width=True):
    try:
        
        df_tsv = pd.read_csv(TSV_FILE_PATH, sep='\t')
        st.session_state['df_tsv'] = df_tsv

        selected_samples_to_upload = []
        for sp in df_tsv["organism"].unique():
            st.subheader(sp)
            df_show = df_tsv[df_tsv["organism"]==sp][["fastq_name", "name", "sample_type", "raw_reads", "organism"]]
            st.dataframe(df_show, use_container_width=True)

            option = st.multiselect(
                "Selecciona las muestras para crear la BD:",
                options=df_show["name"]
            )
            selected_samples_to_upload = selected_samples_to_upload + option

        st.text(selected_samples_to_upload)

    except Exception as e:
        st.error(f"Error al cargar el archivo: {e}")

    if len(st.session_state['df_tsv']) > 0:
        #sample_names_to_upload = df_tsv["name"]
        #selected_samples_to_upload = st.multiselect(
        #    "Selecciona las muestras para crear la BD:",
        #    options=sample_names_to_upload
        #)
        #st.text(selected_samples_to_upload)

        if st.button("Seleccionar muestras", use_container_width=True):
            st.success(f"Se seleccionaron {len(selected_samples_to_upload)} muestra(s).")
    else:
        st.warning("No hay muestras disponibles.")
    

# Pestaña 3: Procesar muestras desde TSV
with tabs[2]:
    st.header("Cargar secuencias en la DB")

    if "df_tsv" in st.session_state and "client" in st.session_state and len(selected_samples_to_upload) > 0:
        df_tsv = st.session_state['df_tsv']
        df_tsv = df_tsv[df_tsv["name"].isin(selected_samples_to_upload)].drop('sample_type', axis=1)
        st.session_state['df_tsv'] = df_tsv

        st.dataframe(df_tsv)

        if st.button("Procesar Muestras", use_container_width=True):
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
                        status_text.warning(f"Muestra '{sample_name}' ya existe en la base de datos.")
                    else:
                        sample = Sample(**sample_dict)
                        sample.save()
                        status_text.info(f"Procesando muestra '{sample_name}'...")
                        upload_sequences_in_tsv(sample_tsv_file, sample)
                        processed_data.append(sample_dict)

                        output_area.write(f"Muestra procesada: {sample_dict}")
                    progress_bar.progress(i / total_rows)

                st.success("Procesamiento de muestras completado.")
                st.session_state['processed_data'] = processed_data
                status_text.empty()
            except Exception as e:
                st.error(f"Error en el procesamiento de muestras: {e}")
    else:
        st.warning("Debe estar conectado a la DB y haber seleccionado al menos una muestra pestañas anteriores.")


# Pestaña 5: Asignar automáticamente
with tabs[3]:

    st.header("Asignar automáticamente")
    if "client" in st.session_state:
        
        #st.header("Asignar automáticamente")

        st.subheader("Seleccione el tipo de modelo a asignar:")

        model_type = st.radio(f"Modelo", options=["human", "bos_taurus", "arabidopsis", "plants"], index=0)

        if st.button("Asignar automaticamente", use_container_width=True):

            st.info("Comenzando asignaciones...")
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

            elif model_type == "arabidopsis":
                selected_genomes_auto = ["arabidopsis"]
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, True)
                st.success(f"Hecho: Asignacion con referencias internas. [{assigner_options.keys()}]")

                # Restamos el blanco
                assigner_options = {'water': Assigner_Water}
                our_references_assignment(assigner_options, True)
                st.success(f"Hecho: Asignacion con blanco. [{assigner_options.keys()}]")

                genomes_assignments(selected_genomes_auto)
                st.success(f"Hecho: Asignacion con genoma. [{assigner_options.keys()}]")

                # Asignacion de rrna, trna y mrna Like
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, False)
                st.success(f"Hecho: Asignacion de rrna, trna y mrna Like. [{assigner_options.keys()}]")

            elif model_type == "plants":
                # Asignacion perfecta con nuestras referencias internas
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, True)

                st.success(f"Hecho: Asignacion perfecta con nuestras referencias internas. [{assigner_options.keys()}]")

                # Asignacion con genoma de arabidopsis
                genomes_assignments(["arabidopsis"])

                st.success("Hecho: Asignacion con genoma de arabidopsis")

                # Restamos el blanco
                assigner_options = {'water': Assigner_Water}
                our_references_assignment(assigner_options, True)
                st.success(f"Hecho: Asignacion con blanco. [{assigner_options.keys()}]")

                # Asignacion con datos de trna y rrna de NCBI
                assigner_options = {
                    'rRNA_NCBI': Assigner_rRNA,
                    'tRNA_NCBI': Assigner_tRNA,
                }
                our_references_assignment(assigner_options, True)
                st.success(f"Hecho: Asignacion con datos de trna y rrna de NCBI. [{assigner_options.keys()}]")

                # Asignacion con genomas de plantas
                selected_genomes_auto = list(SPECIES_DICT.keys())[3:]
                genomes_assignments(selected_genomes_auto)
                st.success("Hecho: Asignacion con genomas de plantas")

                # Asignacion de rrna, trna y mrna Like
                assigner_options = {
                    'rRNA': Assigner_rRNA,
                    'tRNA': Assigner_tRNA,
                    'yRNA': Assigner_yRNA,
                    'miRNA': Assigner_miRNA,
                }
                our_references_assignment(assigner_options, False)
                st.success(f"Hecho: Asignacion de rrna, trna y mrna Like. [{assigner_options.keys()}]")
            else:
                st.error("No se seleccionó correctamente un asignador")
            st.success("Terminado!")
# Pestaña 4: Asignar con Referencias Internas
with tabs[4]:
    st.header("Asignar manualmente con Referencias Internas")
    if "client" in st.session_state:
        samples = Sample.objects()
        sample_names = [sample.name for sample in samples]

        if not sample_names:
            st.warning("No hay muestras disponibles en la base de datos. Primero carga las muestras desde la pestaña anterior.")
        else:
            selected_samples = st.multiselect(
                "Selecciona las muestras para asignar:",
                options=sample_names,
                default=sample_names
            )

            st.subheader("Configurar Asignadores")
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
                "Selecciona los asignadores a utilizar:",
                options=list(assigner_options.keys()),
                default=['rRNA', 'tRNA', 'miRNA']
            )

            STRICT_MODE = st.checkbox("Modo estricto", value=True)

            if st.button("Asignar Muestras", use_container_width=True):
                if not selected_samples:
                    st.warning("Selecciona al menos una muestra para asignar.")
                elif not selected_assigners:
                    st.warning("Selecciona al menos un asignador.")
                else:
                    try:
                        aligners = {key: assigner_options[key] for key in selected_assigners}
                        filtered_samples = Sample.objects(name__in=selected_samples)

                        st.info(f"Realizando asignaciones para {len(filtered_samples)} muestra(s)...")
                        assign_all_unknown(filtered_samples, STRICT_MODE, aligners)

                        assignments_objects = Assignment.objects(
                            fragment="Unknown",
                            type__in=list(aligners.keys())
                        )

                        st.info(f"Actualizando extremos de {len(assignments_objects)} asignaciones...")

                        for obj in assignments_objects:
                            obj.fragment = identify_ends_aux(obj)
                            obj.save()

                        query = query_assigned()

                        st.info(f"Actualizando asignaciones primarias de {len(query)} secuencias...")

                        update_primary_assignments_parallell(query)

                        st.success("Asignaciones completadas con éxito.")
                    except Exception as e:
                        st.error(f"Error durante las asignaciones: {e}")

            st.subheader("Distribución de la base de datos")
            if st.button("Mostrar gráfico de la BD", use_container_width=True):
                visualize_database(selected_samples)
    else:
        st.warning("Primero debe conectarse a su base de datos.")

# Pestaña 5: Asignar con genomas

with tabs[5]:
    st.header("Asignar manualmente con Genomas")
    selected_genomes = st.multiselect(
                "Selecciona los genomas con los que desea asignar:",
                options=list(SPECIES_DICT.keys())
            )
    st.text(selected_genomes)

    if st.button("Asignar con los genomas elegidos", use_container_width=True):

        genomes_assignments(selected_genomes)

