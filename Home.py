import streamlit as st

# Initial Configuration
st.set_page_config(
    page_title="Home - Sequence Processing",
    page_icon="🧬",
    layout="wide"
)

# Main Title
st.title("🧬 Sequence Processing Application")

# Description
st.markdown("""
Welcome to the **Sequence Processing Application**.
Use this application to process samples from RAW files or perform genomic sequence assignments.
Choose one of the following pages to start:
""")

# Column division for navigation organization
col1, col2 = st.columns(2)

with col1:
    st.subheader("📈 Process RAW Samples")
    st.markdown("""
    Upload your RAW files, process the samples, and visualize the generated data.
    This section allows you to prepare data for the assignment steps.
    """)

with col2:
    st.subheader("📊 Genomic Assignments")
    st.markdown("""
    Perform genomic assignments and analyze the distribution of RNA types and genomes.
    Visualize charts for easy result export.
    """)

col3, col4 = st.columns(2)

with col3:
    st.subheader("📁 Samples")
    st.markdown("""
    Visualize all available processed samples to create new databases.
    """)

# Attractive Footer
st.markdown("---")
st.markdown("""
🌐 **KreskoRNATech Team** | 🧬 **Bioinformatics** 💡 Contact us if you need help.
""")
