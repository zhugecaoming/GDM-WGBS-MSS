from pathlib import Path
import argparse
import csv




def main():
    parser = argparse.ArgumentParser(description='Compare the reported candidate regions with harmonised Pinney et al. coordinates.')
    parser.add_argument('candidate_csv', type=Path)
    parser.add_argument('coordinates_csv', type=Path)
    args = parser.parse_args()

    with args.candidate_csv.open(encoding='utf-8-sig', newline='') as handle:
        candidates = list(csv.DictReader(handle))
    with args.coordinates_csv.open(newline='') as stream:
        coordinates = list(csv.DictReader(stream))
    published_regions = [(i, r['chr'], int(r['start']), int(r['end']))
                         for i, r in enumerate(coordinates, 1) if r['type'] == 'DMR']
    cpg_rows = [r for r in coordinates if r['type'] == 'CpG']
    published_cpgs = {(r['chr'], int(r['start'])) for r in cpg_rows}
    region_matches = []
    cpg_matches = []
    for candidate in candidates:
        chromosome = candidate['chr']
        start = int(candidate['start'])
        end = int(candidate['end'])
        candidate_id = candidate['dmr_id']
        for region_id, region_chr, region_start, region_end in published_regions:
            if chromosome == region_chr and start <= region_end and region_start <= end:
                region_matches.append((candidate_id, region_id))
        for cpg_chr, position in sorted(published_cpgs):
            if chromosome == cpg_chr and start <= position <= end:
                cpg_matches.append((candidate_id, f'{cpg_chr}:{position}'))

    print(f'Cohort entries: {len(candidates)}')
    print(f'Published DMRs: {len(published_regions)}')
    print(f'Eligible published CpG entries: {len(cpg_rows)}')
    print(f'Distinct eligible published CpG positions: {len(published_cpgs)}')
    print(f'DMR overlap pairs: {len(region_matches)}')
    print(f'CpG overlap pairs: {len(cpg_matches)}')
    for match in region_matches + cpg_matches:
        print('\t'.join(match))


if __name__ == '__main__':
    main()
