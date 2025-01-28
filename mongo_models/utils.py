from mongoengine import connect, disconnect
import subprocess
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import date
import subprocess
from pathos.multiprocessing import ProcessingPool
from itertools import repeat
from mongo_models.mongo_schema_models import Abundance, Assignment, Sample, Sequence, Query_obj
from mongo_models.mongo_reference_assigners_models import Assigner_Chloroplast, Assigner_Water, Assigner_miRNA, Assigner_SusScrofa, Assigner_Spikein, Assigner_rRNA, Assigner_tRNA, Assigner_yRNA
import tempfile
from Bio import SeqIO
import os


def calculate_percent_included_of_total_reads(reads, cutoff_index):
    raw_reads = reads.sum()
    aggregate_sum = reads.cumsum().iloc[cutoff_index]
    percent = aggregate_sum/raw_reads
    print(f'Percent_included = {percent}, cutoff_index = {cutoff_index}, total_reads = {raw_reads}')
    return percent, aggregate_sum

def register_sequence(entry_dict, sample):
    sequence_string = entry_dict['sequence']

    abundance = Abundance()
    abundance.load_sample(sample)

    sequence = Sequence.objects(seq=sequence_string).first()
    if not sequence:
        sequence = Sequence(seq = sequence_string, length=len(sequence_string)).save()

    abundance.load_sequence(
        pos = entry_dict['idx'],
        reads = entry_dict['reads'], 
        name = entry_dict['name'], 
        sequence_id= sequence.id)

    abundance.save()
    
def upload_sequences_in_tsv(sample_tsv_path, sample):
    CUTOFF_PERCENT = 0.8
    CUTOFF_READS = 30

    df_sample = pd.read_csv(sample_tsv_path, sep='\t')

    reads = df_sample['reads']
    cutoff_index = reads.sub(CUTOFF_READS).abs().idxmin()  # Busca indice proximo a cutoff

    percent_included, aggregate_sum = calculate_percent_included_of_total_reads(reads, cutoff_index)

    if percent_included < CUTOFF_PERCENT:
        cutoff_max_reads = int(reads.sum() * CUTOFF_PERCENT)
        
        cutoff_index = np.flatnonzero(np.isclose(
            df_sample.reads.cumsum().values, cutoff_max_reads, atol=50)
        )[0]

        percent_included, aggregate_sum = calculate_percent_included_of_total_reads(reads, cutoff_index)

        print(f'new percent_included = {percent_included}, new cutoff_index = {cutoff_index}')

    df_sample = df_sample.iloc[0:cutoff_index]
    df_sample['idx'] = df_sample.index
    df_list = df_sample.to_dict('records')

    sample.total_reads = aggregate_sum
    sample.save()

    with ProcessingPool() as pool:
        pool.map(register_sequence, df_list, repeat(sample))

def find_references_by_species(species):
    root =  Path(os.getcwd() + "/assignment/fasta_references_species")
    species_list = list(root.glob('*')) 

    reference_dict = {}

    for species_folder in species_list:
        if species_folder.is_dir():
            if species_folder.stem in species:
                tmp_dict = {}
                species_name = species_folder.stem
                reference_files = list(species_folder.glob('*.fa'))

                for file_posixpath in reference_files:
                    # Extraigo nombres
                    name = file_posixpath.name.split('.')[0]
                    file_path = str(file_posixpath)
                    tmp_dict[name] = file_path

                reference_dict[species_name] = tmp_dict
    print(f'Identified {len(reference_dict)} species')

    reference_files_dict = (reference_dict)
    return reference_files_dict

def build_assigners_by_specie(reference_files_dict, POSSIBLE_ASSIGNERS):
    assigners = {}
    for species, species_dicts in reference_files_dict.items():
        tmp_assigner_list = []

        for type, file_path in species_dicts.items():

            if type in POSSIBLE_ASSIGNERS.keys():

                print(f'creating {type} for {species} with {file_path}')

                tmp_assigner_list.append(
                    POSSIBLE_ASSIGNERS[type](
                        species = species,
                        type = type,
                        reference_file = file_path,
                        DB = "-"
                    )
                )
                
        if len(tmp_assigner_list) != 0:
            assigners[species] = tmp_assigner_list
    print("assigners are: ", assigners)
    return assigners

def assign_all_unknown(filtered_samples, STRICT_MODE, aligners):
    unique_species = set()

    sample_ids = [sample.id for sample in filtered_samples]
    abundance_ids = Abundance.objects(sample__in=sample_ids).scalar('sequence')
    sequence_names = [seq.seq for seq in abundance_ids]
    sequences_to_asign = Query_obj(Sequence.objects(seq__in=sequence_names, primary_assignment='None'))

    print(sequences_to_asign)

    for chunk in sequences_to_asign.partition(100000):
        df_data_sequences = build_wide_table(chunk)
        species = list(df_data_sequences.organism.unique())
        print("Especies...", species)

        unique_species.update(df_data_sequences.organism.unique())

        reference_files_dict = find_references_by_species(species)

        print(reference_files_dict)
        assigners = build_assigners_by_specie(reference_files_dict, aligners)

        tmp_folder = tempfile.TemporaryDirectory().name
        Path(tmp_folder).mkdir(exist_ok=True)
        tmp_fasta_file = F'{tmp_folder}/query_fasta.fa'
        
        for specie in species:  
            if specie in assigners.keys():
                tmp_df = df_data_sequences[df_data_sequences['organism'] == specie]
                
                unique_pairs = tmp_df[['sequence_id','seq']].drop_duplicates()
                unique_pairs_list = unique_pairs.values.tolist()

                with open(tmp_fasta_file, 'w') as fasta_file:
                    for idx, seq in unique_pairs_list:
                        fasta_file.write(f'>{idx}\n{seq}\n')

                print(assigners)
                print(specie)
                for assigner in assigners[specie]:
                    print(f'Assigning  species {specie} with {assigner}')
                    assigner.run(tmp_fasta_file, STRICT_MODE)

            else:
                print(f'No assigner identified for {specie}')

    unique_species_list = list(unique_species)
    print('Done')
    return unique_species_list

def generate_len_table(file):    
    sequences = {}
    for record in SeqIO.parse(file, "fasta"):
        sequences[record.name]= len(str(record.seq))
    return sequences

def identify_ends_aux(obj):
    type_table = {'tRNA' : 80, 'miRNA': 25, 'yRNA' : 96, 
                  'tRNALike' : 80, 'miRNALike': 25, 'yRNALike' : 96}
    # Intento extraer posicion
    position = obj.reference_beg
    if position == 0:
        return "5_end"
    if position:
        # Filtro 5' que es mas facil
        if position < 20:
            return "5_end"
        
        # Si es t, y o mi, tambien es facil
        type = obj.type
        if type in type_table:
            max = type_table[type]

        # El resto es mas complejo
        elif type == 'rRNA' or type == 'rRNALike' :
            try :
                dict = generate_len_table(obj.reference)
                max = dict[obj.name]
            except FileNotFoundError:
                return "Intern"
        try :
            if position > max-50:
                return "3_end"
        except UnboundLocalError:
            print(f'Missing max variable for {obj.name}')
            return 'Intern'
    return 'Intern'

def build_wide_table(query_result):
    dict_list = []
    ids = query_result.get_ids()
    pipeline = [
        {"$lookup": 
            {
                "from": "sequences",
                "localField":"sequence",
                "foreignField" : "_id",
                "as": "sequence_d"
            },
        },
        {"$lookup": 
            {
                "from" : "samples",
                "localField":"sample",
                "foreignField" : "_id",
                "as": "sample_d"
            },
        },
        {"$set": 
            {
                "sequence_d": { '$first': "$sequence_d"} ,
                "sample_d": { '$first': "$sample_d"} ,
                'sample' : { '$first': "$sample_d.name"} 
            }
        },
        {'$replaceRoot': 
            { 
                'newRoot': 
                    { 
                        '$mergeObjects': ["$sample_d", "$sequence_d", "$$ROOT" ] 
                    } 
            } 
        },
        {'$project': 
            {
                'sequence_d': 0,
                'sample_d': 0,
            }
        }
    ]
    objects = Abundance.objects(sequence__in = ids).aggregate(pipeline)
    dict_list = list(objects)
    df = pd.DataFrame(dict_list)

    df['assignment_id'] = df['_id'].astype(str)
    df['sequence_id'] = df['sequence'].astype(str)
    df = df.drop(['_id', 'sequence', 'description', 'doi', 'fastq_name', 'raw_reads'], axis=1, errors='ignore')
    
    return df
      
def query_not_assigned():
    query = Sequence.objects(primary_assignment = 'None')
    return Query_obj(query)

def query_assigned():
    pipeline = [
        {"$lookup" : 
            {"from" : "sequences",
            "localField":"sequence",
            "foreignField" : "_id",
            "as": "join"},
        },
        {
            "$match": {
                "join.type": "Unknown"  # Filtrar para que solo incluya sequences con type="unknown"
            }
        },
        {"$set" :
            {"seq": "$join.seq",
            "_id" : {"$first": "$join._id"}}
        }
        ]
    query = Assignment.objects().aggregate(pipeline)
    return Query_obj(query)

def update_sequences_aux(sequence):
    from mongo_models.mongo_schema_models import Assignment
    assns = Assignment.objects(sequence = sequence.id)
    if assns:
        sequence.type = assns[0].type
        sequence.primary_assignment = assns[0].name
        try:
            sequence.fragment = assns[0].fragment
        except AttributeError:
            sequence.fragment = 'Intern'
        try:
            sequence.reference_position = assns[0].reference_beg
        except AttributeError:
            sequence.reference_position = None
        sequence.save()

def update_primary_assignments_parallell(query_object):
    from pathos.multiprocessing import ProcessingPool
    sequences = Sequence.objects(id__in = query_object.get_ids())
    with ProcessingPool() as pool:
        pool.map(update_sequences_aux, sequences)
