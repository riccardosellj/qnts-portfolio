import pandas as pd
from database_knotinfo import link_list


def load_knots():
    """Load the hyperbolic prime knots up to 13 crossings from KnotInfo.

    Returns a pandas DataFrame with one row per knot and the columns
    name, crossings (int), volume (float), jones (str), pd (str).
    Non-hyperbolic knots (volume 0) and the unknot are discarded.
    """
    records = link_list()
    knots = records[1:]  # exclude the header row
    df = pd.DataFrame(knots, columns=["name", "crossing_number", "volume",
                                      "jones_polynomial", "pd_notation"])
    df = df.rename(columns={"crossing_number": "crossings",
                            "jones_polynomial": "jones",
                            "pd_notation": "pd"})

    df['crossings'] = df['crossings'].astype(int)
    df['volume'] = pd.to_numeric(df['volume'], errors='coerce')
    mask = df['volume'] > 0     # hyperbolic knots only
    df = df[mask].reset_index(drop=True)
    return df
