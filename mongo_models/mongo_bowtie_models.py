from pathlib import Path
import os
import subprocess
from abc import ABC
from Bio import SeqIO

class Bowtie(ABC):
    """
    Main class to work with the bowtie aligner using python"""


    #Path("./bowtie").mkdir(exist_ok=True)

    def index_exists(index, species):
        PATH_INDEX = f"./BOWTIE/BOWTIE_INDEXS/{species}"
        PATH_RESULTS = f"./BOWTIE/BOWTIE_RESULTS/{species}"
        print("in index_exists", len(list(Path(PATH_INDEX).glob(f"{index}*"))) > 1)
        return len(list(Path(PATH_INDEX).glob(f"{index}*"))) > 1
    
    def build_index(reference_fasta, index_name, species):
        currdir = os.getcwd()

        #Path(PATH_INDEX).mkdir(parents=True, exist_ok=True)
        PATH_INDEX = currdir + f"/BOWTIE/BOWTIE_INDEXS/{species}"
        os.chdir(PATH_INDEX)

        try:
            subprocess.run(
                ["bowtie2-build", "--quiet", reference_fasta, index_name],
                check=True
            )
            print("PATH_INDEX", PATH_INDEX)
        except subprocess.CalledProcessError as e:
            print(f"Error al construir el índice: {e}")
            os.chdir(currdir)
            raise

        os.chdir(currdir)

        return index_name

    def align_local_exact_simple(reference_fasta: str, input_fasta: str, output_fasta: str = None):

        reference_path = Path("./assignment/fasta_references_species") / reference_fasta

        if not reference_path.exists():
            print(f"Reference file {reference_fasta} could not be found at {reference_path}")
            return None

        if not Path(input_fasta).exists():
            print(f"Input file {input_fasta} could not be located")
            return None

        if output_fasta is None:
            output_fasta = f"{Path(input_fasta).stem}_aligned_exact.txt"

        references = {}
        for ref_record in SeqIO.parse(reference_path, "fasta"):
            references[ref_record.id] = str(ref_record.seq).upper()

        matches = []
        input_records = SeqIO.parse(input_fasta, "fasta")

        for idx, record in enumerate(input_records):
            matched_reference = None
            match_start, match_end = None, None
            for ref_name, ref_seq in references.items():
                pos = ref_seq.find(str(record.seq).upper())
                if pos != -1:  # Exact match found
                    matched_reference = ref_name
                    match_start = pos + 1  # Start position (1-indexed)
                    match_end = match_start + len(record.seq) - 1  # End position
                    matches.append(f"{record.id} -> {matched_reference} ({match_start}-{match_end})")
                    print(f"Match found for sequence {str(record.seq)} at positions {match_start}-{match_end}")
                    break 
        try:
            print(output_fasta)
            with open(output_fasta, "w") as output_file:
                output_file.write("\n".join(matches))
        except IOError as e:
            print(f"Could not write to output file {output_fasta}: {e}")
            return None

        print(f"Exact alignment results saved in {output_fasta}")
        print(f"Exact alignment results saved in {matches}")
        print(f"Exact alignment results saved in {output_fasta}")
        return output_fasta


    def align_local_one_mis(index, input_fasta, SPECIE_TO_ALIGN):

        if Bowtie.index_exists(index, SPECIE_TO_ALIGN):

            if Path(input_fasta).exists():

                curr_path = os.getcwd()
                output_fasta = curr_path + f"/{Path(input_fasta).stem}_aligned_miss.bam"

                # Alignment
                print("almacenado en:")
                print(output_fasta)

                BOWTIE_INDEX_FOLDERS = curr_path + f"/BOWTIE/BOWTIE_INDEXS/{SPECIE_TO_ALIGN}"

                os.chdir(BOWTIE_INDEX_FOLDERS)
                subprocess.run(
                    [
                        "bowtie2",
                        "--local",
                        "-p",
                        "10",
                        "--very-sensitive-local",
                        "--score-min L,0,1", #"--score-min L,0,0.99",
                        "-x",
                        index,
                        "-f",
                        input_fasta,
                        "-S",
                        output_fasta,
                    ]
                )
                os.chdir(curr_path)
                return output_fasta
            else:
                print(f"input file {input_fasta} could not be located")
        else:
            print(f"Index {index} was not found")
