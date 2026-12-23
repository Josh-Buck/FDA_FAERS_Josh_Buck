"""Tests for the shared-ingredient rule and the copied-report rules. Run: pytest notebooks/_support"""
import pandas as pd
import pytest

import copied_reports as cr
from ingredients import pair_shares_ingredient, shares_ingredient


@pytest.mark.parametrize('a, b', [
    ('CALCIUM', 'CALCIUM CARBONATE'), ('OMEPRAZOLE', 'ESOMEPRAZOLE'), ('SULFAMETHOXAZOLE / TRIMETHOPRIM', 'TRIMETHOPRIM'),
    ('TENOFOVIR ALAFENAMIDE', 'EMTRICITABINE / TENOFOVIR DISOPROXIL'), ('ACYCLOVIR', 'VALACYCLOVIR')])
def test_same_substance(a, b):
    assert shares_ingredient(a, b) and shares_ingredient(b, a) and pair_shares_ingredient(f'{a} + {b}')


@pytest.mark.parametrize('a, b', [
    ('EPINEPHRINE', 'NOREPINEPHRINE'), ('CORTISONE', 'HYDROCORTISONE'), ('IRON', 'SPIRONOLACTONE'),
    ('GLYCERIN', 'NITROGLYCERIN'), ('ESTRADIOL', 'ETHINYL ESTRADIOL')])
def test_different_substances(a, b):
    assert not shares_ingredient(a, b)


ARTICLE = 'Smith J. Hepatic failure after tacrolimus in transplant recipients. Transplantation 2024'
SAME_ARTICLE = 'SMITH J., Hepatic failure after tacrolimus in transplant recipients, TRANSPLANTATION (2024)'


def report(pid, company, article=None, age=43, date=None, drugs='A|B', reactions='X|Y', unit='YR'):
    return {'PRIMARYID': pid, 'MFR_SNDR': company, 'LIT_REF': article, 'AGE': age, 'AGE_COD': unit, 'SEX': 'F',
            'OCCR_COUNTRY': 'CA', 'EVENT_DT': date, 'DRUGS': drugs, 'REACTIONS': reactions}


def removed(*rows, rule):
    # Unrelated citations, so that word rarity means something
    filler = [report(1000 + k, 'Z', f'Author{chr(97 + k % 26)}{chr(97 + k // 26)}xx unrelated{chr(97 + k % 26)}{chr(97 + k // 26)} study', age=20 + k % 60, unit='MON') for k in range(300)]
    r = cr.prepare(pd.DataFrame([*rows, *filler]).set_index('PRIMARYID'))
    pairs = cr.matches(r, rule)
    if pairs.empty:
        return set()
    out = cr.copies(r, pairs)
    return set(out.loc[out['REMOVE'], 'PRIMARYID'])


def test_article_copy_is_removed_and_newest_kept():
    assert removed(report(1, 'P', ARTICLE), report(2, 'Q', SAME_ARTICLE), rule='article') == {1}


@pytest.mark.parametrize('change', [{'age': 44}, {'unit': 'MON'}, {'drugs': 'C|D'}, {'article': None}])
def test_article_rule_needs_every_field(change):
    assert removed(report(1, 'P', ARTICLE), report(2, 'Q', **{'article': SAME_ARTICLE, **change}), rule='article') == set()


def test_one_company_is_never_matched_with_itself():
    assert removed(report(1, 'P', ARTICLE), report(2, 'P', ARTICLE), rule='article') == set()


def test_company_with_most_reports_is_kept_whole():
    rows = report(1, 'P', ARTICLE), report(2, 'P', ARTICLE), report(3, 'Q', ARTICLE)
    assert removed(*rows, rule='article') == {3}


def test_event_rule():
    assert removed(report(1, 'P', date=20250105), report(2, 'Q', date=20250105), rule='event') == {1}
    assert removed(report(1, 'P', date=202501), report(2, 'Q', date=202501), rule='event') == set()  # month only
    assert removed(report(1, 'P', date=20250105), report(2, 'Q', date=20250105, reactions='Z'), rule='event') == set()
    assert removed(report(1, 'P', date=20250105, drugs='A'), report(2, 'Q', date=20250105, drugs='A'), rule='event') == set()


def fields(**change):
    base = {'DRUGS': 'A|B|C|D|E|F', 'REACTIONS': 'X', 'AGE': 60, 'AGE_COD': 'YR', 'SEX': 'M', 'EVENT_DT': 20240301, 'OCCR_COUNTRY': 'US'}
    return base | change


def test_repeats_of_the_main_year():
    long_list = [f'D{k}' for k in range(25)]
    new = pd.DataFrame([fields(DRUGS='A|B'), fields(AGE=61, REACTIONS='Y'), fields(AGE=63, REACTIONS='Y'),
                        fields(DRUGS='|'.join(long_list), AGE=None), fields(DRUGS='|'.join(long_list), OCCR_COUNTRY='FR')], index=[1, 2, 3, 4, 5])
    old = pd.DataFrame([fields(DRUGS='A|B'), fields(), fields(DRUGS='|'.join(long_list[:23]))], index=[11, 12, 13])
    assert list(cr.seen_in_main_year(new, old).values()) == [{1}, {4}, {2}]


def test_look_alikes():
    cases = pd.DataFrame({'DRUGS': ['A|B|C|D|E|F', 'A|B|C|D|E|G', 'A|B|C|D|E|F', 'A|B|C', 'U|V|W|X|Y|Z'],
                          'COUNTRY': 'US', 'SEX': 'M', 'AGE_YEARS': [60, 61, 65, 60, 60]}, index=[1, 2, 3, 4, 5])
    left, right = cr.look_alikes(cases)
    assert set(zip(left, right)) == {(1, 2)}
