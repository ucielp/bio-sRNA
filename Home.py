import streamlit as st

# Configuración inicial
st.set_page_config(
    page_title="Inicio - Procesamiento de Secuencias",
    page_icon="🧬",
    layout="wide"
)

# Título principal
st.title("🧬 Aplicación para procesamiento de secuencias")

# Descripción
st.markdown("""
Bienvenido a la **Aplicación para Procesamiento de Secuencias**. 
Con esta aplicación vas a poder procesar muestras desde archivos RAW o asignar secuencias genómicas.
Elige una de las siguientes páginas para comenzar:
""")

# División en columnas para organizar la navegación
col1, col2 = st.columns(2)

with col1:
    st.subheader("📈 Procesar muestras RAW")
    st.markdown("""
    Sube tus archivos RAW, procesa las muestras y visualiza los datos generados.
    Esta sección te permite preparar los datos para las asignaciones.
    """)

with col2:
    st.subheader("📊 Asignaciones genómicas")
    st.markdown("""
    Realiza asignaciones genómicas y analiza la distribución de tipos de RNA y genomas.
    Visualiza gráficos para exportar los resultados fácilmente.
    """)

col3, col4 = st.columns(2)

with col3:
    st.subheader("📁 Samples")
    st.markdown("""
    Visualiza todas las muestras procesadas disponibles para crear nuevas bases de datos.
    """)

# Footer atractivo
st.markdown("---")
st.markdown("""
🌐 **KreskoRNATech Team** | 🧬 **Bioinformática**  
💡 Si necesitas ayuda, contactanos.
""")
