import streamlit as st
import pandas as pd

st.set_page_config(page_title="Procesamiento de Secuencias", layout="wide")
st.title("Visualización de muestras procesadas")

path = "samples_to_upload.tsv"
df = pd.read_csv(path, sep='\t')
st.session_state.df = df

st.dataframe(st.session_state.df[["fastq_name", "name", "sample_type", "raw_reads", "organism"]], use_container_width=True)

fila_a_eliminar = st.selectbox(
    "Seleccione el número de fila que desea eliminar:",
    st.session_state.df.index
)

col1, col2 = st.columns(2)

with col1:
    if st.button("Eliminar fila", use_container_width=True, type="primary"):
        st.session_state.df = st.session_state.df.drop(fila_a_eliminar).reset_index(drop=True)
        st.success(f"Fila {fila_a_eliminar} eliminada.")
        st.session_state.df.to_csv(path, sep = '\t', index = False)
with col2:
    if st.button("Actualizar tabla", use_container_width=True):
        st.session_state.df = st.session_state.df


# Mostrar el DataFrame actualizado
#st.write("### DataFrame actualizado")
#st.dataframe(st.session_state.df[["fastq_name", "name", "sample_type", "raw_reads", "organism"]], use_container_width=True)

        