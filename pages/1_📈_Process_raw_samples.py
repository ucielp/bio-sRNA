import streamlit as st
import os
import csv
import subprocess
import pandas as pd
from pathlib import Path
import subprocess, multiprocessing
import os
import csv
import subprocess
import pandas as pd
from pathlib import Path
import subprocess, multiprocessing
from datetime import datetime

st.set_page_config(page_title="RAW samples", layout="wide")
st.title("Procesamiento de RAW Samples")

def process_files(input_folder, files):
    data = []
    st.subheader("Información de las muestras")
    for file in files:
        name = file.replace(".fastq.gz", "")

        st.markdown(f"### Configuración para la muestra: **{file}**")
        name = st.text_input(f"Nombre de la muestra para {file}", value=name, key=f"name_{file}")
        organism = st.selectbox(f"Selecciona la especie para {file}", options=["arabidopsis", "human", "bos_taurus"], key=f"organism_{file}")
        sample_type = st.radio(f"La muestra {file} es de SMARTER o TRUSEQ?", options=["SMARTER", "TRUSEQ"], index=0, key=f"sample_type_{file}")

        row = {
            "file_path": os.path.join(input_folder, file),
            "fastq_name": file[:-9],
            "name": name,
            "sample_type": sample_type,
            "raw_reads": "",
            "total_reads": "",
            "source": organism,
            "organism": organism,
            "longitudinal_stage": "0",
            "qc_lost": "",
            "study_group": "Sample",
            "dataset": name,
            "subject_id": name,
            "description": "No",
            "doi": "No",
        }
        data.append(row)

        st.markdown("---")
    return data

tabs = st.tabs([
    "Load RAW Data", 
    "Editar información de muestras", 
    "Procesar muestras"
])

with tabs[0]:
    input_folder = st.text_input("Carpeta de datos RAW", "./raw_samples/test")
    #output_file = st.text_input("Archivo de salida", "metadata.tsv")
    #save_path = st.text_input("Ingrese el path donde desea almacenar los resultados (por defecto el nombre de la carpeta es la fecha actual):", f"streamlit_results/<current_date>")

    if st.button("Load raw samples", use_container_width=True):
        #if save_path == "streamlit_results/<current_date>":
        #    save_path = f'streamlit_results/{datetime.now().strftime("%Y%m%d_%H%M%S")}'

        save_path = f'streamlit_results/{datetime.now().strftime("%Y%m%d_%H%M%S")}'
        output_file = "metadata.tsv"

        st.session_state['save_path'] = save_path
        st.session_state['output_file'] = output_file

        if not os.path.exists(input_folder):
            st.error(f"Carpeta '{input_folder}' no encontrada.")
            st.session_state['files'] = []
        else:
            files = [f for f in os.listdir(input_folder) if f.endswith(".fastq.gz") or f.endswith(".fq.gz")]
            if not files:
                st.warning("No se encontraron archivos .fastq.gz en la carpeta especificada.")
                st.session_state['files'] = []
            else:
                st.session_state['files'] = files
                st.dataframe(pd.DataFrame(files, columns=["Raw sample name(s)"]), use_container_width=True)
                st.success(f"Se encontraron {len(files)} archivos.")
with tabs[1]:  
    if "files" in st.session_state and st.session_state['files'] != []:
        files = st.session_state['files']
        
        data = process_files(input_folder, files)

        if st.button("Guardar información", use_container_width=True):
            header = ["file_path", "fastq_name", "name", "sample_type", "raw_reads", "total_reads", "source", "organism", 
                    "longitudinal_stage", "qc_lost", "study_group", "dataset", "subject_id", "description", "doi"]

            output_file = st.session_state['output_file']
            with open(output_file, mode="w", newline="", encoding="utf-8") as tsv_file:
                writer = csv.DictWriter(tsv_file, fieldnames=header, delimiter="\t")
                writer.writeheader()
                writer.writerows(data)

            st.success(f"Archivo TSV generado en: {output_file}")

            df = pd.DataFrame(data)
            st.dataframe(df)
            st.session_state['data'] = df
            
    else:
        st.warning("Primero debe cargar archivos .fastq.gz en la pestaña anterior")

def get_truseq_trimmed_path(folder_names, entry):
    return str(Path(folder_names['TRIMMED_SEQUENCES']) / Path(entry).name.replace("_trimmed", "").replace(".fastq.gz", ".fq.gz"))

with tabs[2]:
        if "data" in st.session_state:
            st.header("Procesamiento de Archivos")

            output_file = st.session_state['output_file']

            fastqc_before = st.checkbox("Desea generar los archivos FastQC antes del trimming?", value=False)
            fastqc_after = st.checkbox("Desea generar los archivos FastQC después del trimming?", value=False)

            if st.button("Iniciar procesamientos de secuencias", use_container_width=True):

                # Generar nombre de carpeta basado en la fecha y hora actual
                base_path = Path(st.session_state['save_path'])
                base_path.mkdir(parents=True, exist_ok=True)

                # Crear carpetas
                folder_names = {
                    "FASTQCS": base_path / f"FASTQCS",
                    "TRIMMED_SEQUENCES": base_path / f"TRIMMED_SEQUENCES",
                    "FASTQCS_TRIMMEDS": base_path / f"FASTQCS_TRIMMEDS",
                    "COUNTED_READS": base_path / f"COUNTED_READS"
                }

                st.subheader("Creación de directorios")
                #if st.button("Crear carpetas de procesamiento", use_container_width=True):
                for folder in folder_names.values():
                    folder.mkdir(parents=True, exist_ok=True)
                st.success(f"Carpetas creadas con éxito. En la tabla de debajo se muestran los directorios.")
                st.dataframe(folder_names.values(), use_container_width=True)

                # Mostrar DataFrame
                df_fastq_files = st.session_state['data']

                if fastqc_before:
                    st.subheader("FastQC before trimming")
                    #if st.button("Ejecutar FastQC", use_container_width=True):
                    generated_files = []
                    progress = st.progress(0)
                    total_files = len(df_fastq_files['file_path'])
                    for idx, file in enumerate(df_fastq_files['file_path']):
                        st.info(f"Creando FastQC del archivo **{Path(file).stem}**...")
                        subprocess.run(['fastqc', file, '-o', str(folder_names["FASTQCS"])])
                        generated_files.append(folder_names["FASTQCS"] / f"{Path(file).stem}_fastqc.html")
                        progress.progress((idx + 1) / total_files)
                    st.success("FastQC completado.")
                    st.write("Archivos generados:")
                    for gen_file in generated_files:
                        st.markdown(f"- {gen_file}")

                # Implementar lógica de corte y adaptadores
                
                #if st.button("Ejecutar Trimming (SMARTER)", use_container_width=True):
                st.subheader("Smarter Trimming")
                smarter_files = df_fastq_files[df_fastq_files["sample_type"] == "SMARTER"]
                total_files = len(smarter_files["sample_type"])
                if total_files > 0:
                    progress = st.progress(0)
                    st.info(f"Iniciando recorte para **{len(smarter_files)} muestra(s) SMARTER**...")
                    for idx, row in smarter_files.iterrows():
                        input_file = Path(row["file_path"])
                        output_file = folder_names['TRIMMED_SEQUENCES'] / f"{row['name']}.fq.gz"
                        with open(f'{output_file}.log', 'w') as log:
                            subprocess.run([
                                "cutadapt", "-a", "AAAAAAAAAA", "--minimum-length", "18", "-u", "3", "-O", "5", "-n", "2", "-q", "20", "--max-n", "0", "-j", "0", "-o", output_file, input_file
                            ], stdout=log)
                        smarter_files.at[idx, "file_path"] = str(output_file)
                        progress.progress(min((idx + 1) / total_files, 1.0))
                        st.success(f"Archivo procesado de Smarter: {output_file}")
                    #st.write("Procesamiento completo!")
                else:
                    st.info('No hay muestras para procesar con Smarter')            

                #if st.button("Ejecutar Trimming (TruSeq)", use_container_width=True):
                st.subheader("Truseq Trimming")
                cores = multiprocessing.cpu_count()
                truseq_files = df_fastq_files[df_fastq_files["sample_type"] == "TRUSEQ"]
                total_files = len(truseq_files)
                if total_files > 0:
                    progress = st.progress(0)
                    st.info(f"Iniciando recorte para **{len(truseq_files)} muestra(s) TruSeq**...")
                    for idx, entry in truseq_files.iterrows():
                        subprocess.run(["trim_galore", "-j", str(cores), "-o", f"{folder_names['TRIMMED_SEQUENCES']}/", entry["file_path"]])
                        progress.progress(min((idx + 1) / total_files, 1.0))

                        truseq_path = get_truseq_trimmed_path(folder_names,  entry["file_path"])
                        st.success(f"Archivo procesado de Truseq: {truseq_path}")
                    
                    for file in Path(folder_names['TRIMMED_SEQUENCES']).glob("*_trimmed.fq.gz"):
                        new_name = file.name.replace("_trimmed", "")
                        file.rename(file.parent / new_name)
                    
                    df_fastq_files["file_path"] = df_fastq_files["file_path"].apply(
                        lambda x: get_truseq_trimmed_path(folder_names,  x)
                    )

                    #st.write("Procesamiento completo para TruSeq!")
                else:
                    st.info('No hay muestras para procesar con TruSeq')

                if fastqc_after:
                #if st.button("Ejecutar FastQC", use_container_width=True):
                    st.subheader("FastQC after trimming")
                    generated_files = []
                    progress = st.progress(0)
                    total_files = len(df_fastq_files['file_path'])
                    for idx, file in enumerate(df_fastq_files['file_path']):
                        st.info(f"Creando FastQC del archivo **{Path(file).stem}** luego del trimming...")
                        subprocess.run(['fastqc', file, '-o', str(folder_names["FASTQCS_TRIMMEDS"])])
                        generated_files.append(folder_names["FASTQCS_TRIMMEDS"] / f"{Path(file).stem}_fastqc.html")
                        progress.progress((idx + 1) / total_files)
                    st.success("FastQC completado.")
                    st.write("Archivos generados:")
                    for gen_file in generated_files:
                        st.markdown(f"- {gen_file}")


                df_fastq_files['sample_tsv'] = df_fastq_files.agg(
                    lambda x : f'{folder_names["COUNTED_READS"]}/{x["name"]}.tsv', 
                    axis = 1
                )
                df_fastq_files['file_path'] = df_fastq_files['file_path'].str.replace("//", "/", regex=False)

                st.subheader("Colapse reads processing")
                for __, row in df_fastq_files.iterrows():
                    fastq_path = row["file_path"]
                    tsv_path = row["sample_tsv"]

                    st.info(f'Colpsando reads para el archivo **{row["name"]}** en {tsv_path}')
                    Path(tsv_path).parent.mkdir(exist_ok=True)
                    #cmd = f"export TMPDIR={'/tmp'}; zcat {fastq_path} | awk '(NR%4==2)' -| sort | uniq -c | awk '{{if ($1!=1) print $0}}' | sort -nr  > {tsv_path}"
                    cmd = f"export TMPDIR={'/tmp'}; zcat {fastq_path} | awk '(NR%4==2)' | sort | uniq -c | awk '{{if ($1!=1) print $1\"\\t\"$2}}' | sort -nr  > {tsv_path}"
                    
                    subprocess.run(cmd, shell=True, stdout=subprocess.PIPE)

                st.info("Filtering reads < 30")
                for __, row in df_fastq_files.iterrows():
                    sample_tsv = row['sample_tsv']
                    
                    df_fwf = pd.read_csv(sample_tsv, sep='\t', names=['reads', 'sequence'], index_col=False)
                    df_fwf.to_csv(sample_tsv + "_total", sep='\t', index=False)
                    df_fwf = df_fwf[df_fwf['reads'].astype(int) >= 30]
                    df_fwf.to_csv(sample_tsv, sep='\t', index=False)

                st.info(f"Cálculando cantidad de raw reads...")

                df_fastq_files['raw_reads'] = df_fastq_files['sample_tsv'].apply(lambda file: pd.read_csv(file, sep='\t').reads.sum())
                df_fastq_files['total_reads'] = 0
                df_fastq_files = df_fastq_files.drop(columns = ['file_path'])

                to_upload_table = f'samples_to_upload.tsv'
                df_fastq_files.to_csv(to_upload_table, sep='\t', mode='a', index=False, header=False)

                st.info(f"Actualizando rutas de almacenamiento de reads...")
                for __, row in df_fastq_files.iterrows():
                    sample_tsv = row['sample_tsv']
                    df_aux = pd.read_csv(sample_tsv, sep='\t')
                    df_aux['name'] = df_aux.index.astype(str).str.zfill(8)
                    df_aux['name'] = sample_tsv + '_' +  df_aux['name']
                    df_aux.to_csv(sample_tsv, sep = '\t', index = False)

                st.success(f"Procesamiento de muestras terminado con éxito! **Archivo TSV resumen almacenado en {st.session_state['output_file']}**")