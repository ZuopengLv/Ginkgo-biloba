from pathlib import Path
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.dimensions import ColumnDimension

BASE = Path('/Users/zuopenglv/Downloads/同步空间/Ginkgo/Fungi')
SOURCE = BASE / 'results/tables/Fig5_unassigned_per_sample.csv'
OUTPUT = BASE / 'results/tables/Supplementary_Table_S2_Unassigned_Functional_Categories.xlsx'

# Input values are the counts exported by 05_Ginkgo_Function_Fig5.R.
df = pd.read_csv(SOURCE)
expected_columns = [
    'Sample', 'Organ', 'Domain', 'Total_OTUs', 'Unassigned_OTUs',
    'Unassigned_OTU_pct', 'Total_Reads', 'Unassigned_Reads',
    'Unassigned_Read_pct'
]
assert list(df.columns) == expected_columns
assert len(df) == 24
assert set(df['Domain']) == {'Bacteria', 'Fungi'}
assert set(df['Organ']) == {'Leaf', 'Stem', 'Root'}
assert (df['Total_OTUs'] > 0).all() and (df['Total_Reads'] > 0).all()
assert (df['Unassigned_OTUs'] <= df['Total_OTUs']).all()
assert (df['Unassigned_Reads'] <= df['Total_Reads']).all()

# Independently reproduce the R script's rounding and averaging convention.
df['Calc_OTU_pct'] = (100 * df['Unassigned_OTUs'] / df['Total_OTUs']).round(2)
df['Calc_Read_pct'] = (100 * df['Unassigned_Reads'] / df['Total_Reads']).round(2)
assert (df['Calc_OTU_pct'] - df['Unassigned_OTU_pct']).abs().max() < 1e-9
assert (df['Calc_Read_pct'] - df['Unassigned_Read_pct']).abs().max() < 1e-9

expected = {}
for domain in ['Bacteria', 'Fungi']:
    domain_df = df[df['Domain'] == domain]
    for organ in ['Overall', 'Leaf', 'Stem', 'Root']:
        subset = domain_df if organ == 'Overall' else domain_df[domain_df['Organ'] == organ]
        expected[(domain, organ)] = {
            'n': len(subset),
            'otu': round(subset['Calc_OTU_pct'].mean(), 2),
            'read': round(subset['Calc_Read_pct'].mean(), 2),
        }

wb = Workbook()
ws = wb.active
ws.title = 'Table S2'
raw = wb.create_sheet('Per-sample data')

navy = '17365D'
blue = '2F75B5'
light_blue = 'D9EAF7'
light_grey = 'F2F2F2'
white = 'FFFFFF'
dark = '1F1F1F'
thin_grey = Side(style='thin', color='B7C9D6')
medium_navy = Side(style='medium', color=navy)

# Main supplementary table.
ws.merge_cells('A1:F1')
ws['A1'] = 'Supplementary Table S2. Percentages of OTUs and reads unassigned to FAPROTAX or FungalTraits categories'
ws['A1'].font = Font(name='Arial', size=12, bold=True, color=white)
ws['A1'].fill = PatternFill('solid', fgColor=navy)
ws['A1'].alignment = Alignment(horizontal='left', vertical='center', wrap_text=True)
ws.row_dimensions[1].height = 42

ws.merge_cells('A2:F2')
ws['A2'] = 'Values are unweighted means of sample-level percentages, following 05_Ginkgo_Function_Fig5.R.'
ws['A2'].font = Font(name='Arial', size=10, italic=True, color='44546A')
ws['A2'].alignment = Alignment(vertical='center')
ws.row_dimensions[2].height = 22

headers = ['Domain', 'Functional database', 'Organ', 'No. of samples', 'Unassigned OTUs (%)', 'Unassigned reads (%)']
for col, header in enumerate(headers, 1):
    cell = ws.cell(row=4, column=col, value=header)
    cell.font = Font(name='Arial', size=10, bold=True, color=white)
    cell.fill = PatternFill('solid', fgColor=blue)
    cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    cell.border = Border(bottom=medium_navy)
ws.row_dimensions[4].height = 34

last_raw_row = len(df) + 1

def r_round_2(expression):
    """Positive-number equivalent of R's ties-to-even round(x, 2)."""
    return f'=IF(ROUND(MOD(({expression})*100,1),8)=0.5,EVEN(INT(({expression})*100))/100,ROUND(({expression}),2))'

row = 5
summary_cells = {}
for domain, database in [('Bacteria', 'FAPROTAX'), ('Fungi', 'FungalTraits')]:
    for organ in ['Overall', 'Leaf', 'Stem', 'Root']:
        ws.cell(row=row, column=1, value=domain)
        ws.cell(row=row, column=2, value=database)
        ws.cell(row=row, column=3, value=organ)
        if organ == 'Overall':
            ws.cell(row=row, column=4, value=f"=COUNTIF('Per-sample data'!$C$2:$C${last_raw_row},$A{row})")
            otu_mean = f"AVERAGEIF('Per-sample data'!$C$2:$C${last_raw_row},$A{row},'Per-sample data'!$F$2:$F${last_raw_row})"
            read_mean = f"AVERAGEIF('Per-sample data'!$C$2:$C${last_raw_row},$A{row},'Per-sample data'!$I$2:$I${last_raw_row})"
            ws.cell(row=row, column=5, value=r_round_2(otu_mean))
            ws.cell(row=row, column=6, value=r_round_2(read_mean))
        else:
            ws.cell(row=row, column=4, value=f"=COUNTIFS('Per-sample data'!$C$2:$C${last_raw_row},$A{row},'Per-sample data'!$B$2:$B${last_raw_row},$C{row})")
            otu_mean = f"AVERAGEIFS('Per-sample data'!$F$2:$F${last_raw_row},'Per-sample data'!$C$2:$C${last_raw_row},$A{row},'Per-sample data'!$B$2:$B${last_raw_row},$C{row})"
            read_mean = f"AVERAGEIFS('Per-sample data'!$I$2:$I${last_raw_row},'Per-sample data'!$C$2:$C${last_raw_row},$A{row},'Per-sample data'!$B$2:$B${last_raw_row},$C{row})"
            ws.cell(row=row, column=5, value=r_round_2(otu_mean))
            ws.cell(row=row, column=6, value=r_round_2(read_mean))
        summary_cells[(domain, organ)] = row
        for col in range(1, 7):
            cell = ws.cell(row=row, column=col)
            cell.font = Font(name='Arial', size=10, bold=(organ == 'Overall'), color=dark)
            cell.fill = PatternFill('solid', fgColor=(light_blue if organ == 'Overall' else white))
            cell.alignment = Alignment(horizontal=('left' if col <= 3 else 'center'), vertical='center')
            cell.border = Border(bottom=thin_grey)
        ws.cell(row=row, column=5).number_format = '0.00'
        ws.cell(row=row, column=6).number_format = '0.00'
        ws.row_dimensions[row].height = 21
        row += 1

ws.merge_cells('A14:F14')
ws['A14'] = 'Notes'
ws['A14'].font = Font(name='Arial', size=10, bold=True, color=navy)
ws['A15'] = '1. An OTU was classified as unassigned when it had no positive assignment to any category in the corresponding database.'
ws.merge_cells('A15:F15')
ws['A16'] = '2. Sample-level percentages were calculated as 100 × unassigned OTUs (or reads) / total OTUs (or reads), rounded to two decimals before averaging.'
ws.merge_cells('A16:F16')
ws['A17'] = '3. Overall values average all 12 samples within each domain; organ values average the four samples from that organ.'
ws.merge_cells('A17:F17')
for r in range(15, 18):
    ws.cell(row=r, column=1).font = Font(name='Arial', size=9, color='44546A')
    ws.cell(row=r, column=1).alignment = Alignment(wrap_text=True, vertical='top')
    ws.row_dimensions[r].height = 28

widths = {'A': 14, 'B': 22, 'C': 13, 'D': 16, 'E': 22, 'F': 23}
for col, width in widths.items():
    ws.column_dimensions[col].width = width
ws.sheet_view.showGridLines = False
ws.freeze_panes = 'A5'
ws.auto_filter.ref = 'A4:F12'
ws.print_area = 'A1:F17'
ws.page_setup.orientation = 'landscape'
ws.page_setup.fitToWidth = 1
ws.page_setup.fitToHeight = 1
ws.sheet_properties.pageSetUpPr.fitToPage = True
ws.oddFooter.center.text = 'Supplementary Table S2'
ws.oddFooter.right.text = 'Page &P of &N'

# Traceable per-sample input data and formulas.
raw_headers = ['Sample', 'Organ', 'Domain', 'Total OTUs', 'Unassigned OTUs', 'Unassigned OTUs (%)', 'Total reads', 'Unassigned reads', 'Unassigned reads (%)']
for col, header in enumerate(raw_headers, 1):
    cell = raw.cell(row=1, column=col, value=header)
    cell.font = Font(name='Arial', size=10, bold=True, color=white)
    cell.fill = PatternFill('solid', fgColor=navy)
    cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    cell.border = Border(bottom=medium_navy)
raw.row_dimensions[1].height = 32

for idx, record in df.iterrows():
    r = idx + 2
    values = [record['Sample'], record['Organ'], record['Domain'], int(record['Total_OTUs']), int(record['Unassigned_OTUs'])]
    for col, value in enumerate(values, 1):
        raw.cell(row=r, column=col, value=value)
    raw.cell(row=r, column=6, value=f'=ROUND(100*E{r}/D{r},2)')
    raw.cell(row=r, column=7, value=int(record['Total_Reads']))
    raw.cell(row=r, column=8, value=int(record['Unassigned_Reads']))
    raw.cell(row=r, column=9, value=f'=ROUND(100*H{r}/G{r},2)')
    for col in range(1, 10):
        cell = raw.cell(row=r, column=col)
        cell.font = Font(name='Arial', size=10, color=dark)
        cell.fill = PatternFill('solid', fgColor=(light_grey if r % 2 == 0 else white))
        cell.alignment = Alignment(horizontal=('left' if col <= 3 else 'center'), vertical='center')
        cell.border = Border(bottom=Side(style='hair', color='D9E1F2'))
    raw.cell(row=r, column=6).number_format = '0.00'
    raw.cell(row=r, column=9).number_format = '0.00'

raw_widths = [12, 12, 14, 14, 19, 22, 14, 19, 22]
for col, width in enumerate(raw_widths, 1):
    raw.column_dimensions[get_column_letter(col)].width = width
raw.sheet_view.showGridLines = False
raw.freeze_panes = 'A2'
raw.auto_filter.ref = f'A1:I{last_raw_row}'
raw.print_title_rows = '1:1'
raw.page_setup.orientation = 'landscape'
raw.page_setup.fitToWidth = 1
raw.page_setup.fitToHeight = 0
raw.sheet_properties.pageSetUpPr.fitToPage = True

wb.calculation.fullCalcOnLoad = True
wb.calculation.forceFullCalc = True
wb.calculation.calcMode = 'auto'
wb.save(OUTPUT)

# Structural checks before formula recalculation.
check = load_workbook(OUTPUT, data_only=False)
assert check.sheetnames == ['Table S2', 'Per-sample data']
assert check['Table S2'].max_row == 17
assert check['Per-sample data'].max_row == 25
assert check['Table S2']['E5'].data_type == 'f'
assert check['Per-sample data']['F2'].data_type == 'f'

print(f'Created: {OUTPUT}')
print('Independent QA values (Domain, Organ, n, OTU %, reads %):')
for key, value in expected.items():
    print(key[0], key[1], value['n'], f"{value['otu']:.2f}", f"{value['read']:.2f}")
