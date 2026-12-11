import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from database_knotinfo import link_list




def load_knots():
    records = link_list()
    knots = records[1:]  # Exclude the header row
    df = pd.DataFrame(knots, columns=["name", "crossing_number", "volume","jones_polynomial", "pd_notation"])
    df = df.rename(columns={"crossing_number": "crossings","jones_polynomial": "jones","pd_notation": "pd"})

    df['crossings'] = df['crossings'].astype(int)
    df['volume'] = pd.to_numeric(df['volume'], errors='coerce')
    mask = df['volume'] > 0    
    df = df[mask].reset_index(drop=True) # we consider only knots with positive volume
    return df