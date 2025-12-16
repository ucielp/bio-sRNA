import streamlit as st
import pandas as pd
import os # Importamos os para verificar la existencia del archivo

# Configuración inicial
st.set_page_config(page_title="Processed Samples Visualization", layout="wide")
st.title("Visualization of Processed Samples")

path = "samples_to_upload.tsv"

if not os.path.exists(path):
    st.error(f"File not found: {path}. Please run the RAW Samples Processing step first.")
else:
    # Cargar y guardar el DataFrame en session_state para mantener los cambios al eliminar filas
    df = pd.read_csv(path, sep='\t')
    st.session_state['df'] = df

    st.subheader("Current Processed Samples")
    # Mostrar solo las columnas relevantes
    st.dataframe(st.session_state.df[["fastq_name", "name", "sample_type", "raw_reads", "organism"]], use_container_width=True)

    st.markdown("---")
    st.subheader("Delete Sample")
    
    # El SelectBox debe usar el nombre de la muestra o una combinación identificativa
    # Usaremos el índice, ya que el código original lo usaba, pero mostrar el nombre es mejor UX.
    
    # Crear una lista de opciones con el índice y el nombre para mejor claridad
    df_display = st.session_state.df.copy()
    df_display['Display_Name'] = df_display.index.astype(str) + " - " + df_display['name']
    
    fila_a_eliminar_option = st.selectbox(
        "Select the sample (row index) you wish to delete:",
        df_display['Display_Name']
    )
    
    # Extraer el índice original del string seleccionado
    fila_a_eliminar_index = int(fila_a_eliminar_option.split(" - ")[0])

    col1, col2 = st.columns(2)

    with col1:
        if st.button("Delete Selected Sample", use_container_width=True, type="primary"):
            # Eliminar la fila por su índice
            st.session_state['df'] = st.session_state.df.drop(fila_a_eliminar_index).reset_index(drop=True)
            
            # Sobreescribir el archivo TSV con el DataFrame actualizado
            st.session_state['df'].to_csv(path, sep='\t', index=False)
            
            st.success(f"Row {fila_a_eliminar_index} ({df_display.loc[fila_a_eliminar_index, 'name']}) successfully deleted.")
            # La actualización se verá al recargar la página
            st.rerun() 
            
    with col2:
        if st.button("Reload Table", use_container_width=True):
            # Forzar la recarga del DataFrame desde el archivo TSV (aunque no es estrictamente necesario aquí)
            st.session_state['df'] = pd.read_csv(path, sep='\t')
            st.success("Table reloaded.")
            st.rerun()
