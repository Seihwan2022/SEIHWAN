"""
Kinase Database Module

Contains information about major kinase families and individual kinases.
Includes therapeutic targets and their characteristics.
"""

# Major kinase families and subfamilies
KINASE_FAMILIES = {
    'TK': 'Tyrosine Kinase',
    'STK': 'Serine/Threonine Kinase',
    'TKL': 'Tyrosine Kinase-Like',
    'CMGC': 'CDK, MAPK, GSK3, CLK families',
    'AGC': 'PKA, PKG, PKC families',
    'CaMK': 'Calcium/calmodulin-dependent kinases',
    'STE': 'Homologs of yeast Sterile kinases',
    'CK1': 'Casein Kinase 1',
    'PIKK': 'Phosphatidylinositol 3-kinase-related kinases'
}

# Comprehensive kinase database with therapeutic relevance
KINASE_DATABASE = {
    # Receptor Tyrosine Kinases (RTKs)
    'EGFR': {
        'name': 'Epidermal Growth Factor Receptor',
        'family': 'TK',
        'subfamily': 'EGFR',
        'description': 'Key driver in multiple cancers, especially NSCLC',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Gefitinib', 'Erlotinib', 'Osimertinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['ERBB2', 'ERBB4']
    },
    'HER2': {
        'name': 'Human Epidermal Growth Factor Receptor 2',
        'family': 'TK',
        'subfamily': 'EGFR',
        'description': 'Overexpressed in breast cancer',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Lapatinib', 'Neratinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['EGFR', 'ERBB4']
    },
    'BCR-ABL': {
        'name': 'BCR-ABL Fusion Protein',
        'family': 'TK',
        'subfamily': 'ABL',
        'description': 'Driver mutation in chronic myeloid leukemia',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Imatinib', 'Dasatinib', 'Nilotinib'],
        'selectivity_importance': 'critical',
        'off_target_concerns': ['SRC', 'KIT', 'PDGFR']
    },
    'VEGFR2': {
        'name': 'Vascular Endothelial Growth Factor Receptor 2',
        'family': 'TK',
        'subfamily': 'VEGFR',
        'description': 'Angiogenesis target in cancer',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Sunitinib', 'Sorafenib', 'Pazopanib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['VEGFR1', 'VEGFR3', 'PDGFR']
    },
    'PDGFR': {
        'name': 'Platelet-Derived Growth Factor Receptor',
        'family': 'TK',
        'subfamily': 'PDGFR',
        'description': 'Involved in angiogenesis and fibrosis',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Imatinib', 'Sunitinib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['KIT', 'FLT3']
    },
    'ALK': {
        'name': 'Anaplastic Lymphoma Kinase',
        'family': 'TK',
        'subfamily': 'ALK',
        'description': 'Fusion protein in NSCLC',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Crizotinib', 'Alectinib', 'Ceritinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['ROS1', 'MET']
    },
    'MET': {
        'name': 'Hepatocyte Growth Factor Receptor',
        'family': 'TK',
        'subfamily': 'MET',
        'description': 'Oncogenic driver and resistance mechanism',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Crizotinib', 'Capmatinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['RON', 'AXL']
    },

    # Serine/Threonine Kinases
    'BRAF': {
        'name': 'B-Raf Proto-Oncogene',
        'family': 'STK',
        'subfamily': 'RAF',
        'description': 'V600E mutation in melanoma and other cancers',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Vemurafenib', 'Dabrafenib', 'Encorafenib'],
        'selectivity_importance': 'critical',
        'off_target_concerns': ['CRAF', 'ARAF']
    },
    'MEK1': {
        'name': 'Mitogen-Activated Protein Kinase Kinase 1',
        'family': 'STK',
        'subfamily': 'MAP2K',
        'description': 'MAPK pathway component',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Trametinib', 'Cobimetinib', 'Binimetinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['MEK2']
    },
    'ERK1': {
        'name': 'Extracellular Signal-Regulated Kinase 1',
        'family': 'CMGC',
        'subfamily': 'MAPK',
        'description': 'Terminal kinase in MAPK pathway',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Ulixertinib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['ERK2', 'ERK5']
    },
    'PI3K': {
        'name': 'Phosphatidylinositol 3-Kinase',
        'family': 'PIKK',
        'subfamily': 'PI3K',
        'description': 'Key signaling kinase in cell growth',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Alpelisib', 'Idelalisib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['mTOR', 'ATM', 'ATR']
    },
    'AKT1': {
        'name': 'AKT Serine/Threonine Kinase 1',
        'family': 'AGC',
        'subfamily': 'AKT',
        'description': 'Central node in PI3K/AKT pathway',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Ipatasertib', 'Capivasertib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['AKT2', 'AKT3', 'PKA']
    },
    'mTOR': {
        'name': 'Mechanistic Target of Rapamycin',
        'family': 'PIKK',
        'subfamily': 'mTOR',
        'description': 'Master regulator of cell metabolism',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Everolimus', 'Temsirolimus', 'Sapanisertib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['PI3K', 'DNA-PK']
    },

    # CDK Family
    'CDK4': {
        'name': 'Cyclin-Dependent Kinase 4',
        'family': 'CMGC',
        'subfamily': 'CDK',
        'description': 'Cell cycle regulator',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Palbociclib', 'Ribociclib', 'Abemaciclib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['CDK6', 'CDK2', 'CDK1']
    },
    'CDK6': {
        'name': 'Cyclin-Dependent Kinase 6',
        'family': 'CMGC',
        'subfamily': 'CDK',
        'description': 'Cell cycle regulator',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Palbociclib', 'Ribociclib', 'Abemaciclib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['CDK4', 'CDK2', 'CDK1']
    },

    # Aurora Kinases
    'AURKA': {
        'name': 'Aurora Kinase A',
        'family': 'STK',
        'subfamily': 'Aurora',
        'description': 'Mitotic kinase',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Alisertib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['AURKB', 'AURKC']
    },
    'AURKB': {
        'name': 'Aurora Kinase B',
        'family': 'STK',
        'subfamily': 'Aurora',
        'description': 'Mitotic kinase',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Barasertib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['AURKA', 'AURKC']
    },

    # JAK Family
    'JAK1': {
        'name': 'Janus Kinase 1',
        'family': 'TK',
        'subfamily': 'JAK',
        'description': 'Cytokine signaling',
        'therapeutic_area': 'Inflammation',
        'known_inhibitors': ['Ruxolitinib', 'Tofacitinib', 'Upadacitinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['JAK2', 'JAK3', 'TYK2']
    },
    'JAK2': {
        'name': 'Janus Kinase 2',
        'family': 'TK',
        'subfamily': 'JAK',
        'description': 'Hematopoietic signaling',
        'therapeutic_area': 'Hematology',
        'known_inhibitors': ['Ruxolitinib', 'Fedratinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['JAK1', 'JAK3', 'TYK2']
    },
    'JAK3': {
        'name': 'Janus Kinase 3',
        'family': 'TK',
        'subfamily': 'JAK',
        'description': 'Immune cell signaling',
        'therapeutic_area': 'Immunology',
        'known_inhibitors': ['Tofacitinib'],
        'selectivity_importance': 'critical',
        'off_target_concerns': ['JAK1', 'JAK2', 'TYK2']
    },

    # SRC Family
    'SRC': {
        'name': 'SRC Proto-Oncogene',
        'family': 'TK',
        'subfamily': 'SRC',
        'description': 'Non-receptor tyrosine kinase',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Dasatinib', 'Bosutinib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['LYN', 'FYN', 'YES1']
    },

    # BTK
    'BTK': {
        'name': 'Bruton Tyrosine Kinase',
        'family': 'TK',
        'subfamily': 'TEC',
        'description': 'B-cell receptor signaling',
        'therapeutic_area': 'Hematology',
        'known_inhibitors': ['Ibrutinib', 'Acalabrutinib', 'Zanubrutinib'],
        'selectivity_importance': 'critical',
        'off_target_concerns': ['EGFR', 'ITK', 'TEC']
    },

    # FLT3
    'FLT3': {
        'name': 'FMS-Like Tyrosine Kinase 3',
        'family': 'TK',
        'subfamily': 'FLT3',
        'description': 'AML driver mutation',
        'therapeutic_area': 'Hematology',
        'known_inhibitors': ['Midostaurin', 'Gilteritinib', 'Quizartinib'],
        'selectivity_importance': 'critical',
        'off_target_concerns': ['KIT', 'PDGFR']
    },

    # ROS1
    'ROS1': {
        'name': 'ROS Proto-Oncogene 1',
        'family': 'TK',
        'subfamily': 'ROS',
        'description': 'Fusion protein in NSCLC',
        'therapeutic_area': 'Oncology',
        'known_inhibitors': ['Crizotinib', 'Entrectinib'],
        'selectivity_importance': 'high',
        'off_target_concerns': ['ALK', 'MET']
    },

    # GSK3B
    'GSK3B': {
        'name': 'Glycogen Synthase Kinase 3 Beta',
        'family': 'CMGC',
        'subfamily': 'GSK3',
        'description': 'Metabolic and signaling regulator',
        'therapeutic_area': 'Neurodegeneration',
        'known_inhibitors': ['Tideglusib'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['GSK3A', 'CDK1', 'CDK5']
    },

    # ROCK
    'ROCK1': {
        'name': 'Rho-Associated Protein Kinase 1',
        'family': 'AGC',
        'subfamily': 'ROCK',
        'description': 'Cytoskeletal regulation',
        'therapeutic_area': 'Fibrosis',
        'known_inhibitors': ['Fasudil'],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['ROCK2', 'PKA', 'PKC']
    },

    # MAPKAPK2
    'MAPKAPK2': {
        'name': 'MAP Kinase-Activated Protein Kinase 2',
        'family': 'CaMK',
        'subfamily': 'MAPKAPK',
        'description': 'Stress response kinase',
        'therapeutic_area': 'Inflammation',
        'known_inhibitors': [],
        'selectivity_importance': 'medium',
        'off_target_concerns': ['MAPKAPK3', 'CHK1']
    }
}


def get_kinase_info(kinase_name):
    """
    Retrieve information about a specific kinase

    Args:
        kinase_name (str): Name of the kinase

    Returns:
        dict: Kinase information or None if not found
    """
    return KINASE_DATABASE.get(kinase_name.upper())


def get_kinases_by_family(family):
    """
    Get all kinases in a specific family

    Args:
        family (str): Kinase family code (e.g., 'TK', 'STK')

    Returns:
        dict: Dictionary of kinases in the family
    """
    return {
        name: info for name, info in KINASE_DATABASE.items()
        if info['family'] == family.upper()
    }


def get_therapeutic_targets(therapeutic_area):
    """
    Get kinases relevant to a therapeutic area

    Args:
        therapeutic_area (str): Therapeutic area (e.g., 'Oncology', 'Inflammation')

    Returns:
        dict: Dictionary of relevant kinases
    """
    return {
        name: info for name, info in KINASE_DATABASE.items()
        if info['therapeutic_area'].lower() == therapeutic_area.lower()
    }


def get_high_selectivity_targets():
    """
    Get kinases where selectivity is critical or high importance

    Returns:
        dict: Dictionary of kinases requiring high selectivity
    """
    return {
        name: info for name, info in KINASE_DATABASE.items()
        if info['selectivity_importance'] in ['critical', 'high']
    }


def get_kinase_list():
    """
    Get list of all kinase names

    Returns:
        list: List of kinase names
    """
    return list(KINASE_DATABASE.keys())


def get_off_target_concerns(kinase_name):
    """
    Get list of potential off-target kinases

    Args:
        kinase_name (str): Name of the target kinase

    Returns:
        list: List of off-target kinase names
    """
    kinase_info = get_kinase_info(kinase_name)
    if kinase_info:
        return kinase_info.get('off_target_concerns', [])
    return []
