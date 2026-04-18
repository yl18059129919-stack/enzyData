from smiles_resolver import resolve_smiles


def resolve_dataframe(df):
    df["substrate_smiles"] = df["substrate_name"].apply(resolve_smiles)
    df["product_smiles"] = df["product_name"].apply(resolve_smiles)
    return df
