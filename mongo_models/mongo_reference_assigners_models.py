from abc import ABC, abstractmethod
from mongo_models.mongo_bowtie_models import Bowtie
from time import perf_counter

from mongo_models.mongo_schema_models import Chloroplast, Water, Spikein, SusScrofa, miRNA, rRNA, tRNA, vaultRNA, yRNA

class Assigner(ABC):

    reference_file = None
    reference_index = None
    species = None

    @abstractmethod
    def create_specific_assignment(self, ref_name):
        pass

    def __init__(self, reference_file, species, type, DB):
        self.type = type
        self.reference_file = reference_file
        self.species = species
        self.index = f'{species}_{type}'
        if not Bowtie.index_exists(self.index, species):
            print("in __init__...", self.index, species)
            self.index = Bowtie.build_index(reference_file, self.index, species)
        super().__init__()

    def __repr__(self) -> str:
        return f"{self.species}:{self.__class__.__name__}"

    def read_MD_field_to_get_mutations(self, item):
        """ This function reads out the MD field of a sam file and keeps only lowercases (mutations)"""
        if type(item[-1]) == str:
            return item[-1].islower()
        return item[-1] is None

    def run(self, input_fasta, strict):
        
        t1 = perf_counter()

        #self.db_connection()

        print(f'-----Assigning  species {self.species} and {strict}')
        if strict == True:
            print("Alineamiento exacto")
            alignment_result = Bowtie.align_local_exact_simple(f'{self.species}/{self.type}.{self.species}.fa', input_fasta)
        
            if alignment_result is None:
                t2 = 0
                print("Alignment result is None. Skipping further processing.")
            else:
                with open(alignment_result, "r") as result_file:
                    for line in result_file:
                        print("Line: ", line)
                        record_id, rest = line.strip().split(" -> ")
                        matched_reference, positions = rest.split(" (")
                        reference_beg, reference_end = map(int, positions[:-1].split("-"))

                        info_dict = {
                            'sequence': record_id,
                            'name': matched_reference,
                            'species': self.species,
                            'reference': self.reference_file,
                            'is_primary': True,
                            'type': self.type,
                            'reference_beg': reference_beg,
                            'reference_end': reference_end,
                            'mutations': []
                        }

                        assignment = self.create_specific_assignment(info_dict)
                        assignment.save()
                
                t2 = perf_counter()
            print(f"{self.__class__.__name__}: DONE after {t2 - t1}")


        else:
            alignment_result = Bowtie.align_local_one_mis(f'{self.species}_{self.type}', input_fasta, self.species)

            import pysam
            # Alineo con bowtie. Busco alineamientos
            with pysam.Samfile(alignment_result, "rb") as samfile:
                print(f'Analyzing output {alignment_result}')
                for read in samfile.fetch():
                    # QC basico, solo me quedo con lo mapeado
                    if read.is_mapped and read.header and not read.is_qcfail:
                        # Extraigo mutaciones si estan presentes en el read
                        mutations = []
                        if read.has_tag('MD'):
                            mutations = list(filter(self.read_MD_field_to_get_mutations, read.get_aligned_pairs(with_seq=True)))
                        # Construyo diccionario con variables
                        info_dict = {
                            'sequence' : read.query_name,
                            'name' : read.reference_name,
                            'species' : self.species,
                            'reference' : self.reference_file,
                            'is_primary' : True,
                            'type' : self.type,
                            'reference_beg' : read.reference_start,
                            'reference_end'  :read.reference_end,
                            'mutations' : mutations
                        }
                        assignment = self.create_specific_assignment(info_dict)
                        assignment.save()
            
            t2 = perf_counter()
            print(f"{self.__class__.__name__}: DONE after {t2 - t1}")

class Assigner_yRNA(Assigner):
    def create_specific_assignment(self, info_dict):
        assignment = yRNA(**(info_dict))
        return assignment


class Assigner_circRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = vaultRNA(**(info_dict))
        return assignment

""" # PLANTAS ESPECIES
class Assigner_tRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        
        if "-" not in info_dict['name']:
            # Liverwort_tRNA_Val_gac_chloroplast
            name_parts = info_dict['name'].split("_")
            try:
                info_dict['name'] = name_parts[2] + "_" + name_parts[0]
            except:
                print(" roto ")
                print(info_dict['name'])
                print(name_parts)
                raise Exception
            
            if 'chloroplast' in info_dict['name']:
                info_dict['name'] = info_dict['name'] + "_chloroplast"

            info_dict['anticodon']= "-" #name_parts[3]
            info_dict['loci'] = "-" #"-".join(name_parts[-2:])
        else:
            name_parts = info_dict['name'].split("-")
            info_dict['name'] = name_parts[-4] + "_Like"
            info_dict['anticodon']= name_parts[-3]
            info_dict['loci'] = "-".join(name_parts[-2:])
        assignment = tRNA(**(info_dict))
        return assignment
"""

class Assigner_tRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        name_parts = info_dict['name'].split("-")

        info_dict['name'] = name_parts[-4]
        info_dict['anticodon']= name_parts[-3]
        info_dict['loci'] = "-".join(name_parts[-2:])
        assignment = tRNA(**(info_dict))
        return assignment

class Assigner_miRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = miRNA(**(info_dict))
        return assignment

class Assigner_Spikein(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = Spikein(**(info_dict))
        return assignment

class Assigner_SusScrofa(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = SusScrofa(**(info_dict))
        return assignment
class Assigner_Water(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = Water(**(info_dict))
        return assignment

class Assigner_Chloroplast(Assigner):

    def create_specific_assignment(self, info_dict):
        assignment = Chloroplast(**(info_dict))
        return assignment

class Assigner_rRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        name_parts = info_dict['name'].split("_")

        info_dict['subunit'] = name_parts[1]
        if len(name_parts) > 2: 
            info_dict['fragment'] = "_".join(name_parts[2:])
        else :
            info_dict['fragment'] = 'Indetermined'
        assignment = rRNA(**(info_dict))
        return assignment
""" # PLANTAS ESPECIES
class Assigner_rRNA(Assigner):

    def create_specific_assignment(self, info_dict):
        name_parts = info_dict['name'].split("_")

        info_dict['subunit'] = name_parts[1]
        if len(name_parts) > 2: 
            info_dict['species'] = name_parts[2]

        info_dict['fragment'] = 'Indetermined'

        assignment = rRNA(**(info_dict))
        return assignment
"""