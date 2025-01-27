import streamlit as st
from mongoengine import connect, disconnect
import pandas as pd
from itertools import cycle
from mongo_models.mongo_schema_models import Assignment, Query_obj, Sample, Sequence
from mongo_models.utils import (
    build_wide_table, upload_sequences_in_tsv, assign_all_unknown, query_assigned,
    update_primary_assignments_parallell, identify_ends_aux
)
from mongo_models.mongo_reference_assigners_models import (
    Assigner_Chloroplast, Assigner_Water, Assigner_miRNA,
    Assigner_SusScrofa, Assigner_Spikein, Assigner_rRNA,
    Assigner_tRNA, Assigner_yRNA
)
import tempfile
import plotly.express as px
from mongo_models.utils import identify_ends_aux
from mongo_models.utils import query_assigned, update_primary_assignments_parallell

st.set_page_config(page_title="Procesamiento de Secuencias", layout="wide")
st.title("Aplicación para procesamiento de secuencias")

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
    'other': '#F4EEEE',
    'Other' : '#F4EEEE'
}

# Pestañas principales
tabs = st.tabs([
    "Conectarse a la BD", 
    "Cargar muestras desde TSV", 
    "Procesar muestras desde TSV", 
    "Asignar con referencais internas", 
    "Asignar con genomas"
])

with tabs[0]:
    DATABASE_NAME = st.text_input("Nombre de la base de datos", "DB_TEST")
    PORT = st.number_input("Puerto", value=27017)

    if st.button("Conectar a la Base de Datos"):
        disconnect(alias='minerva')
        connect(alias='minerva', db=DATABASE_NAME, port=PORT)
        st.success("Conexión establecida con la base de datos.")


# Pestaña 1: Cargar muestras desde TSV
with tabs[1]:
    st.header("Cargar Muestras desde TSV")
    TSV_FILE_PATH = st.text_input("Ruta del archivo TSV", "./arabidopsis.tsv")

    if st.button("Cargar Archivo TSV"):
        try:
            df_tsv = pd.read_csv(TSV_FILE_PATH, sep='\t')
            st.session_state['df_tsv'] = df_tsv
            st.dataframe(df_tsv[["fastq_name", "name", "raw_reads"]])
            st.success("Archivo TSV cargado correctamente.")
        except Exception as e:
            st.error(f"Error al cargar el archivo: {e}")

# Pestaña 2: Procesar muestras desde TSV
with tabs[2]:
    st.header("Procesar Muestras desde TSV")

    if "df_tsv" in st.session_state:
        df_tsv = st.session_state['df_tsv']
        st.dataframe(df_tsv)

        if st.button("Procesar Muestras"):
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
        st.warning("Primero carga un archivo TSV en la pestaña anterior.")

# Pestaña 3: Asignar con genomas
with tabs[3]:
    st.header("Asignar muestras con Referencias internas")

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
            'yRNA': Assigner_yRNA,
            'miRNA': Assigner_miRNA,
            'Chloroplast': Assigner_Chloroplast,
            'water': Assigner_Water,
            'SusScrofa': Assigner_SusScrofa,
            'Spikein': Assigner_Spikein
        }
        selected_assigners = st.multiselect(
            "Selecciona los asignadores a utilizar:",
            options=list(assigner_options.keys()),
            default=['rRNA', 'tRNA', 'yRNA']
        )

        STRICT_MODE = st.checkbox("Modo estricto", value=True)

        if st.button("Asignar Muestras"):
            if not selected_samples:
                st.warning("Selecciona al menos una muestra para asignar.")
            elif not selected_assigners:
                st.warning("Selecciona al menos un asignador.")
            else:
                try:
                    aligners = {key: assigner_options[key] for key in selected_assigners}
                    filtered_samples = Sample.objects(name__in=selected_samples)

                    st.info(f"Realizando asignaciones para {len(filtered_samples)} muestra(s)...")
                    assign_all_unknown(None, STRICT_MODE, aligners)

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

        if st.button("Mostrar gráfico de la BD"):
            st.subheader("Distribución de la base de datos")
            try:
                sequences = Sequence.objects()

                if sequences:
                    assignment_df = build_wide_table(Query_obj(sequences))

                    col1, col2 = st.columns(2)

                    with col1:
                        bar_gen_2 = px.histogram(
                            assignment_df,
                            x="sample",
                            y="percent",
                            color="type",
                            color_discrete_map=color_discrete_map_types,
                            barnorm='percent'
                        )
                        bar_gen_2 = bar_gen_2.update_xaxes(categoryorder="category ascending")
                        st.plotly_chart(bar_gen_2, use_container_width=True)

                    with col2:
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
