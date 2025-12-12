import matplotlib.pyplot as plt
import numpy as np

def plot_risk_by_ancestry(states, p_values, gene, rsid):
    mask = ~np.isnan(p_values)
    labels = np.array(states)[mask]
    vals   = p_values[mask]

    plt.figure(figsize=(8,4))
    plt.bar(labels, vals)
    plt.xticks(rotation=90)
    plt.ylabel("P(risk allele | ancestry)")
    plt.title(f"{gene} ({rsid})")
    plt.tight_layout()
