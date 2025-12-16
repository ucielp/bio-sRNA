
from mongoengine import StringField, IntField, FloatField,ReferenceField, EmbeddedDocumentListField, Document, EmbeddedDocument, ObjectIdField, LazyReferenceField, ListField, BooleanField, ValidationError
     
class Sample(Document):
    '''Class for the sample record created from each fastq file'''
    name = StringField(required=True, unique=True)
    raw_reads = IntField()
    total_reads = IntField()
    source = StringField()
    organism = StringField()
    longitudinal_stage = IntField()
    qc_lost = FloatField()
    study_group = StringField()
    dataset = StringField()
    subject_id = StringField()
    description = StringField()
    fastq_name = StringField()
    doi = StringField()
    meta = {
        'db_alias': 'default',
        'collection': 'samples',
        'strict': False
    }
    
    @classmethod
    def get_fields(self):
        return [field for field in self._fields]

class Sequence(Document):
    '''Class for each unique sequence aligned to a reference genome'''
    
    seq = StringField(required=True, unique = True)
    length = IntField()
    type = StringField(default = 'Unknown')
    primary_assignment = StringField(default = 'None')
    fragment = StringField(default = 'Unknown')
    reference_position = IntField(default = None)
    meta = {
        'db_alias': 'default',
        'collection': 'sequences',
        'strict': False
    }

    @classmethod
    def get_fields(self):
        return [field for field in self._fields]

class BowtieIndex(Document):
    '''Class for each index and input sequence aligned to a previous created query'''
    index_name = StringField(required=True, unique = True)
    sequence = StringField(required=True, unique = False)
    meta = {
        'db_alias': 'default',
        'collection': 'bowtie_indexes',
        'strict': False
    }

    @classmethod
    def get_fields(self):
        return [field for field in self._fields]
      
class Abundance(Document):
    """Class linking sequences and samples together
    Requires calling both from_sample and setup_values before pushing to db
    """

    sample = ReferenceField( Sample ,required=True)
    sequence = ReferenceField(Sequence ,required=True)
    pos = IntField(required= True)
    reads = IntField(required=True)
    total_reads = IntField(required=True)
    percent = FloatField()
    name = StringField()

    def load_sample(self, sample : Sample):
        """Loads relevant fields from a sample object.

        Args:
            sample (Sample): Sample to reference
        """
        self.sample = sample.id
        self.total_reads = sample.total_reads

    def load_sequence(self, sequence_id, reads, name, pos):
        """Loads relevant fields for the sequence being referenced

        Args:
            sequence_id (_type_): oid of the sequence object
            reads (_type_): number of times the sequence is in the sample
            name (_type_): alias for simple identification
            pos (_type_): top x sequence in sample
        """
        self.sequence = sequence_id
        self.reads = reads
        self.percent = self.reads / self.total_reads
        self.name = name
        self.pos = pos
        
    @classmethod
    def get_fields(self):
        return [field for field in self._fields]
    
    meta = {
        'db_alias': 'default',
        'collection': 'abundances'
    }

class Query_obj():
    """
    Standard return object of a query to the database.
    Contains a list of sequence and id pairs inside a data array
    """

    class Entry:
        """
        Internal class to store pairs of sequence, id strings
        """
        def __init__(self, pair : list):
            """From sequence, id pair

            Args:
                pair (_type_): sequence, id pair
            """
            self.seq, self.id = pair
            if type(self.seq) == list:
                self.seq = self.seq[0]

        def __init__(self, sequence : str, id : str):
            """sequence and id as separate parameters

            Args:
                sequence (str): sequence
                id (str): oid _id
            """
            self.seq = sequence
            if type(self.seq) == list:
                self.seq = self.seq[0]
            self.id = id

        #def __getitem__(self, item):
        #    return getattr(self, item)

        def __repr__(self) -> str:
            return f'{str(self.as_dict())}'
        
        def __hash__(self):
            return hash((self.seq))
        
        def __eq__(self, other) -> bool:
            return self.seq == other.seq

        def as_dict(self):
            return self.__dict__

    def __init__(self, mongoengine_query : list = []):
        """Build query result from a mongoengine query
        Supports aggregate pipelines and standard querysets

        Args:
            query (list): list of query result objects
        """

        # For aggregate pipeline results, list of dicts
        if any('_id' in d for d in mongoengine_query):
            self.data = [self.Entry(d['seq'], d['_id']) for d in mongoengine_query]

        # For standard QuerySet objects
        elif any('id' in d for d in mongoengine_query):
            self.data = [self.Entry(d['seq'], d['id']) for d in mongoengine_query]

        else:
            self.data = []
        #improve with multiple fields + iterable

    def __repr__(self):
        return(f'Query object - {len(self.data)} sequences inside')

    def __len__(self):
        return len(self.data)

    def __sub__(self, other):
        new_obj = Query_obj()
        new_obj.data  = list(set(self.data) - set(other.data))
        return new_obj

    def get(self) -> list:
        """sequences, ids = get

        Returns:
            _type_: list of entry pairs
        """
        return self.data

    def get_dict(self) -> list:
        """sequences, ids = get

        Returns:
            _type_: (seq, id) list of dictionary
        """
        return [q.as_dict() for q in self.data]
    
    def get_sequences(self) -> list:
        return [x.seq for x in self.data]

    def get_ids(self) -> list:
        return [x.id for x in self.data]

    def write_fasta(self, fasta_name: str) -> None:
        """Writes fasta file with oids as sequence names

        Args:
            fasta_name (str): name of fiel to write
        """
        with open(fasta_name, 'w') as file:
            for entry in self.data:
                file.write(f'>{entry.id}\n{entry.seq}\n')

    def partition(self, size):
        """Iterate over the data in chunks of specified size

        Args:
            size (int): chunk size

        Yields:
            list: chunk of entries
        """
        total_chunks = (len(self.data) + size - 1) // size  # Calculate total number of chunks
        print(f"Total chunks to process: {total_chunks}")

        for i in range(0, len(self.data), size):
            chunk_data = self.data[i:i + size]
            remaining_chunks = total_chunks - (i // size + 1)
            print(f"Yielding chunk {i // size + 1}/{total_chunks}, {remaining_chunks} chunks remaining")
            # Create a new instance of Query_obj for each chunk
            chunk_query_obj = Query_obj()
            chunk_query_obj.data = chunk_data
            yield chunk_query_obj


class Assignment(Document):
    '''Class for each map record to different references'''
    sequence = ReferenceField(Sequence, required=True, reverse_delete_rule=2)
    name = StringField(required=True)    # Nombre de la asignacion
    type = StringField(required= True)   # Tipo de secuencia, derivado de clase
    reference = StringField()            # Archivo de referencia usado
    species = StringField()
    is_primary = BooleanField()
    reference_beg = IntField()
    reference_end = IntField()
    mutations = ListField()
    fragment = StringField(default = 'Unknown')
    meta = {'allow_inheritance': True,
            'db_alias': 'default',
            'collection': 'assignments',
            'indexes' : [
                'sequence',
                'species'
            ]
    }

    @classmethod
    def get_fields(self):
        return [field for field in self._fields]

class tRNA(Assignment):
    anticodon = StringField()
    loci = StringField()

class rRNA(Assignment):
    subunit = StringField()
    fragment = StringField()

class vaultRNA(Assignment):
    pass

class yRNA(Assignment):
    end = StringField()
    pass

class miRNA(Assignment):
    pass

class Spikein(Assignment):
    pass

class SusScrofa(Assignment):
    pass

class Water(Assignment):
    pass

class Chloroplast(Assignment):
    pass

class GenomeAssignment(Assignment):
    ''' Assignment from genome alignment and annotation'''
    organism = StringField()    #Genoma de referencia usado
    gene_type = StringField()
    gene_id = StringField()
    gene_name = StringField()
    transcript_type = StringField()
    transcript_name = StringField()
    transcript_id = StringField()

    def __repr__(self):
        return f'{self.gene_type=}{self.gene_id=}{self.gene_name=}'

    def __str__(self):
        return f'{self.gene_type=}{self.gene_id=}{self.gene_name=}'
    
class GenomeAlignment(Document):
    '''Class for the alignment record created from each sam file'''
    sequence = ReferenceField(Sequence, required=True, reverse_delete_rule=2)
    genome_name = StringField()
    reference_name = StringField()
    reference_id = IntField()
    reference_start = IntField()
    mapping_quality = IntField()
    cigarstring = StringField()
    next_reference_id = IntField()
    next_reference_start = IntField()
    query_alignment_length = IntField()
    query_sequence = StringField()
    query_qualities = ListField()
    tags = ListField()

    def set_index(self, idx):
        self.idx = idx

    def get_bed_string(self):
        return f'{self.reference_name}\t{self.reference_start}\t{self.reference_start + self.query_alignment_length}\t{self.sequence.id}'

    meta = {
        'db_alias': 'default',
        'collection': 'genome_alignments',
        'strict': False
    }


    @classmethod
    def get_fields(self):
        return [field for field in self._fields]
