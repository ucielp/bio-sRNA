def filter_cigar_dict(cigar_list, filter_dict = {}) :
    
    ## If read only has matches just return trues
    #print(cigar_list, "len: ", len(cigar_list))
    import copy
    filter_copy = copy.deepcopy(filter_dict)
    length = len(cigar_list)
    if length == 1:
        return True
    
    #Otherwise, check all elements except matches
    for idx, pair in enumerate(cigar_list):
        type, amount = pair
        if type == 4: # Do you allow soft clipping in either end?
            if idx == 0 and filter_copy['soft_beg']:
                continue
            elif idx == length - 1 and filter_copy['soft_end']:
                continue
            else:
                return False
        elif type == 1: # How many of these do you want to allow?
            filter_copy['insertion'] -= amount
            if filter_copy['insertion'] < 0:
                return False

        elif type == 2:
            filter_copy['deletion'] -= amount
            if filter_copy['deletion'] < 0:
                return False

        elif(type == 3):
            filter_copy['skip'] -= amount
            if filter_copy['skip'] < 0:
                return False
            
    return True


def extract_read_features_dict(read):
    read_dict = {
        'sequence': read.query_name,
        'reference_name': str(read.reference_name),
        'reference_id': read.reference_id,
        'reference_start': read.reference_start,
        'mapping_quality': read.mapping_quality,
        'cigarstring': read.cigarstring,
        'next_reference_id': read.next_reference_id,
        'next_reference_start': read.next_reference_start,
        'query_alignment_length': read.query_alignment_length,
        'query_sequence': read.query_sequence,
        'query_qualities': read.query_qualities,
        'tags': read.tags
    }
    return read_dict

def __split_and_join(s :str):
    # From > Note "ubiquitin fusion protein, putative, expressed";
    # To    > Note "ubiquitin_fusion_protein,_putative,_expressed";
    parts = s.strip().split(' ')
    left = parts[0]
    right = '_'.join(parts[1:])
    return(left, right)

def extract_attributes_from_intersection_result(intersection_result: str):
    """Generate a dictionary with the attrs of any bedstring

    Args:
        intersection_result (str): any tab separated columns with an attrs field
        something (tab) hgnc_id "HGNC:37102"; feature2 "value2"
    {hgnc_id : 'xxx', 'feature2' : 'value2'}
    """

    # 4ta linea de los query contiene el id de la seq
    sequence_id = intersection_result[3]

    # Parto la ultima linea en componentes
    attributes = intersection_result[-1].split(';')

    # Construyo diccionario
    attrs = dict(__split_and_join(s) for s in attributes if ' ' in s)

    # Elimino elementos vacios
    attrs_clean = {k: str(v).strip('"') for k, v in attrs.items()}

    # secuencia, atributos
    return (sequence_id, attrs_clean)

def get_subnames_references():
    return {
        'A' : 'Ala'	,
        'C'	:'Cys',	
        'G'	:'Gly',	
        'H'	:'His',	
        'I'	:'Ile',	
        'L'	:'Leu',	
        'M'	:'Met',	
        'P'	:'Pro',	
        'S'	:'Ser',	
        'T'	:'Thr',	
        'V'	:'Val',	
        'D'	:'Asp',	
        'E'	:'Glu',	
        'F'	:'Phe',	
        'K'	:'Lys',	
        'N'	:'Asn',	
        'Q'	:'Gln',	
        'R'	:'Arg',
        'W'	:'Trp',	
        'Y'	:'Tyr',
        'X' : 'Unk',
        'Z' : 'Glx',
        'B' : 'Asx',
        'U' : 'Sec',
        'J' : 'Xle'
    }


def extract_attributes_from_intersection_result_new(intersection_result: str):

    # 1ra columna de GFF3 contiene el ID de la secuencia (no la cuarta)
    sequence_id = intersection_result[0]

    # Parto la ultima columna (que contiene los atributos) en componentes
    attributes = intersection_result[-1].split(';')

    # Construyo un diccionario usando 'key=value'
    attrs = {}
    for attribute in attributes:
        if '=' in attribute:  # Asegúrate de que el atributo tenga una clave y un valor
            key, value = attribute.split('=', 1)
            attrs[key.strip()] = value.strip('"').strip()  # Eliminar comillas y espacios
            #print(attribute)

    """
    # Manejar casos especiales como tRNA, rRNA, etc.
    if 'gene_biotype' in attrs:
        if attrs['gene_biotype'] == 'rRNA':
            attrs['type'] = 'rRNA'
            # Puedes hacer algún ajuste específico si lo necesitas, como cambiar el nombre
            if 'product' in attrs:
                attrs['name'] = f"rRNA_{attrs['product'].split('_')[0]}"
        elif attrs['gene_biotype'] == 'tRNA':
            attrs['type'] = 'tRNA'
            # Cambiar nombre si lo deseas
            if 'product' in attrs:
                attrs['name'] = f"tRNA_{attrs['product'].split('-')[-1]}"
    
    # También puedes manejar otros tipos de ARN según sea necesario
    elif 'transcript_biotype' in attrs:
        if attrs['transcript_biotype'] == 'rRNA':
            attrs['type'] = 'rRNA'
        elif attrs['transcript_biotype'] == 'tRNA':
            attrs['type'] = 'tRNA'
    """
    # Eliminamos elementos vacíos de los atributos
    attrs_clean = {k: str(v).strip('"') for k, v in attrs.items()}

    # secuencia, atributos
    return sequence_id, attrs_clean

def clean_dict(dictionary: dict, keys_to_keep: list):
    """removes unwanted entries from a dictionary

    Args:
        dictionary (dict): dictionary with potentially unwanted keys
        keys_to_keep (list): list of valid keys

    Returns:
        _type_: dictionary without unwanteed keys
    """
    dict_you_want = {your_key: dictionary[your_key]
                     for your_key in dictionary.keys() if your_key in keys_to_keep}
    return dict_you_want