**biofluid-sRNA: Computational Pipeline for Biofluid Small RNA Analysis**

A robust, reproducible pipeline for the comprehensive profiling of small RNA biotypes in biofluid sequencing data. Quantifies fragments directly by sequence, enabling an accurate and bias-aware analysis of all sRNA types (tDRs, rRFs, etc.).

⚙️ **Requirements & Setup**
This pipeline is built using Python and relies on Jupyter Notebooks for execution. It also requires a MongoDB instance for storing sequence and assignment data.

Clone this repository:

**Bash**

git clone https://github.com/YourUsername/biofluid-sRNA.git
Install required Python packages.

Ensure your MongoDB connection parameters are correctly defined within the notebook files (e.g., DATABASE_NAME variable).

🚀 **Usage Steps**

The analysis is executed sequentially through three Jupyter Notebooks (.ipynb). Do not skip or change the order.


**Step 1: sequences_processing.ipynb**

This notebook handles the initial preparation of raw sequencing data:

Input: Raw sequencing files (e.g., FASTQ).

Action: Filters sequences based on quality and abundance (e.g., minimum read count).

Output: Cleansed sequence data converted into a flat file format (e.g., TSV/TXT) and loaded into the MongoDB.



**Step 2: our_assignments.ipynb**

This notebook performs high-priority assignments using curated internal reference databases:

Action: Maps sequences against specific biotype databases (miRNA, tRNA, rRNA, yRNA) to determine the exact fragment identity.

Note: This step is crucial for the pipeline's unique feature of sequence-level, biotype-specific quantification.


**Step 3: genome_assigments.ipynb**

This notebook performs final assignments for sequences that remain unassigned:

Action: Maps remaining unknown sequences to the full reference genome for the specified species (e.g., human or bos taurus).

Output: Final, comprehensive assignment data is stored in the database, ready for downstream statistical analysis.
