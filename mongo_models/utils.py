from mongoengine import connect, disconnect
import subprocess
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import date
import subprocess
from pathos.multiprocessing import ProcessingPool
from itertools import repeat
from mongo_models.mongo_models import Abundance, Sample, Sequence, Query_obj
import tempfile
from Bio import SeqIO


def query_not_assigned() -> Query_obj:
    query = Sequence.objects(primary_assignment = 'None')
    return Query_obj(query)