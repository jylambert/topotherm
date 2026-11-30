

def extract_results(model):
    """Extract the values of all active variables as one Series per variable."""
    return {
        v.name: pd.Series(v.extract_values(), name=v.name)
        for v in model.component_objects(pyo.Var, active=True)
    }