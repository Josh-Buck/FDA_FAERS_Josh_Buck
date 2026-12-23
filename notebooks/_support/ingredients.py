"""One rule for "do these two names contain the same substance?", used by notebooks 03, 03b, 16, 19 and 21.

Whole ingredient names are compared. Two ingredients count as the same substance when
1. the names are equal,
2. one name is the start of the other, in whole words (CALCIUM and CALCIUM CARBONATE), or
3. they are on the short list below: mirror-image forms, prodrugs, breakdown products and
   antibody conjugates of one drug.

The earlier rule looked for one name anywhere inside the other. It also dropped pairs of different
drugs, such as epinephrine + norepinephrine, iron + spironolactone and glycerin + nitroglycerin.
"""
import re

SAME_SUBSTANCE = {frozenset(pair) for pair in [
    ('ACYCLOVIR', 'VALACYCLOVIR'), ('ALBUTEROL', 'LEVALBUTEROL'), ('AMPHETAMINE', 'DEXTROAMPHETAMINE'),
    ('AMPHETAMINE', 'METHAMPHETAMINE'), ('BUPRENORPHINE', 'NORBUPRENORPHINE'), ('CARBIDOPA', 'FOSCARBIDOPA'),
    ('CETIRIZINE', 'LEVOCETIRIZINE'), ('CITALOPRAM', 'ESCITALOPRAM'), ('ECGONINE', 'BENZOYLECGONINE'),
    ('EPINEPHRINE', 'RACEPINEPHRINE'), ('FENTANYL', 'DESPROPIONYLFENTANYL'), ('FENTANYL', 'NORFENTANYL'),
    ('FILGRASTIM', 'PEGFILGRASTIM'), ('GANCICLOVIR', 'VALGANCICLOVIR'), ('KETAMINE', 'ESKETAMINE'),
    ('LANSOPRAZOLE', 'DEXLANSOPRAZOLE'), ('LATANOPROST', 'LATANOPROSTENE BUNOD'), ('LEVODOPA', 'FOSLEVODOPA'),
    ('LORATADINE', 'DESLORATADINE'), ('LORAZEPAM', 'DELORAZEPAM'), ('METHYLPHENIDATE', 'DEXMETHYLPHENIDATE'),
    ('MODAFINIL', 'ARMODAFINIL'), ('MORPHINE', '6-ACETYLMORPHINE'), ('MORPHINE', 'DIAMORPHINE'),
    ('OFLOXACIN', 'LEVOFLOXACIN'), ('OMEPRAZOLE', 'ESOMEPRAZOLE'), ('PHENYTOIN', 'FOSPHENYTOIN'),
    ('TENOFOVIR ALAFENAMIDE', 'TENOFOVIR DISOPROXIL'), ('TRAMADOL', 'DESMETRAMADOL'),
    ('TRASTUZUMAB', 'ADO-TRASTUZUMAB EMTANSINE'), ('TRASTUZUMAB', 'FAM-TRASTUZUMAB DERUXTECAN'),
    ('VENLAFAXINE', 'DESVENLAFAXINE'),
]}


def ingredients(name):
    """The ingredients of a drug name. Combination products are written with a slash between ingredients."""
    return {part.strip() for part in re.split(r'[/\\]', name.upper()) if part.strip()}


def same_substance(a, b):
    return a == b or a.startswith(b + ' ') or b.startswith(a + ' ') or frozenset((a, b)) in SAME_SUBSTANCE


def shares_ingredient(a, b):
    """True if any ingredient of drug a is the same substance as any ingredient of drug b."""
    return any(same_substance(x, y) for x in ingredients(a) for y in ingredients(b))


def pair_shares_ingredient(pair):
    """The same test for a pair written as 'DRUG A + DRUG B'."""
    return shares_ingredient(*pair.split(' + ', 1))
