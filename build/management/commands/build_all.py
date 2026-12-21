from django.core.management.base import BaseCommand, CommandError
from django.core.management import call_command
import os
from django.conf import settings

import datetime

from build import ligand_imports


class Command(BaseCommand):
    help = 'Runs all build functions'

    def add_arguments(self, parser):
        parser.add_argument('-p', '--proc',
                            type=int,
                            action='store',
                            dest='proc',
                            default=1,
                            help='Number of processes to run')
        parser.add_argument('-t', '--test',
                            action='store_true',
                            dest='test',
                            default=False,
                            help='Include only a subset of data for testing')
        # parser.add_argument('--hommod',
        #                     action='store_true',
        #                     dest='hommod',
        #                     default=False,
        #                     help='Include build of homology models')
        parser.add_argument('--no_reload',
                            action='store_true',
                            dest='no_reload',
                            default=False,
                            help='Skip ligand dump reload scripts')
        parser.add_argument('--phase',
                            type=int,
                            action='store',
                            dest='phase',
                            default=None,
                            help='Specify build phase to run (1 or 2, default: None)')
        parser.add_argument('--gtp_api_key',
                            type=str,
                            action='store',
                            dest='gtp_api_key',
                            required=True,
                            help='Specify the Guide To Pharmacology API key to use for downloading ligand data')
        ligand_imports.add_arguments(parser)

    def ligand_import_steps(self, options):
        """The ligand interactions, right after build_structures (build.ligand_imports)."""
        return ligand_imports.steps(options)

    def handle(self, *args, **options):
        if options['test']:
            print('Running in test mode')

        phase1 = [
            ['clear_cache'],
            ['build_common'],
            ['build_citations'],
            ['build_human_proteins'],
            ['build_blast_database'],
            ['build_other_proteins', {'constructs_only': options['test'] ,'proc': options['proc']}], # build only constructs in test mode
            ['build_classification_annotations'],
            ['build_annotation', {'proc': options['proc']}],
            ['build_blast_database'],
            ['build_links'],
            ['build_construct_proteins'],
            ['build_experimental_data_light', {'test_run': options['test'], 'no_reload': options['no_reload'], 'gtp_api_key': options['gtp_api_key']}],
            ### ['build_all_gtp_ligands', {'test_run': options['test']}],
            ### ['build_endogenous_data_from_gtp_source', {'test_run': options['test']}],
            ['build_bias_preprocess_data', {'test_run': options['test']}],
            ### ['build_balanced_ligands', {'test_run': options['test']}],
            ### ['build_chembl_data', {'test_run': options['test']}],
            ['build_mutant_data', {'test_run': options['test']}],
            ['build_structures', {'proc': options['proc'], 'skip_cn': options['test']}],
            *(self.ligand_import_steps(options) if options['phase'] in (None, 1) else []),
            ['build_consensus_sequences', {'proc': options['proc']}],
            ['build_g_proteins'],
            ['build_consensus_sequences', {'proc': options['proc'], 'signprot': 'Alpha'}],
            ['build_arrestins'],
            ['build_coupling_data'],
            ['build_consensus_sequences', {'proc': options['proc'], 'signprot': 'Arrestin'}],
            ['build_signprot_complex'],
            ['build_g_protein_structures', {'proc': options['proc']}],
            ['build_arrestin_structures'],
            ['build_structure_extra_proteins'],
            ['build_structure_model_rmsd'],
            ['build_gain_domain'],
            ['build_blast_database']
        ]
        phase2 = [
            ['build_structure_angles', {'proc': options['proc']}],
            ['build_construct_data', {'proc': options['proc']}],
            ['update_construct_mutations', {'proc': options['proc']}],
            ['build_protein_sets'],
            ['build_drugs_updated'],
            ['build_mutational_landscape'],
            ['build_residue_sets'],
            ['build_dynamine_annotation', {'proc': options['proc']}],
            ['build_complex_interactions'],
            ['assign_structure_states'],
            ['build_contact_representative'],
            ['build_mammalian_representative'],
            ['upload_excel_bias_pathways'],
            ['build_receptor_similarity'],
            ['build_treenetwork'],
            ['build_structure_similarity'],
            ['build_clustercoord'],
            ['build_ligand_search'],
            ['build_text'],
            ['build_frontend_table_datasources'],
        ]
        phase3 = [
            ['build_complex_models', {'proc': options['proc'], 'parser' : 'alphafoldcomplex', 'model_set_name' : 'AlphaFold_multimer_non_phys', 'cleaned_seq_csv' : os.sep.join([settings.DATA_DIR, 'structure_data', 'AlphaFold_multimer_non_phys', 'cleaned_seqs.csv']) }],
            ['build_complex_models', {'proc': options['proc'], 'parser' : 'alphafoldcomplex', 'model_set_name' : 'AlphaFold_multimer_phys' }],
            ['build_complex_models', {'proc': options['proc'], 'parser' : 'alphafoldcomplex', 'model_set_name' : 'AlphaFold_multimer_G_protein' }],
            ['build_complex_models', {'proc': options['proc'], 'parser' : 'alphafoldcomplex', 'model_set_name' : 'Arrestins_AF_models', "deposition_date": '2024-10-31'}],
            ['build_complex_models', {'proc': options['proc'], 'parser' : 'boltztwocomplex', 'model_set_name' : 'boltz2_complex', "deposition_date": '2026-03-01'}],
            ['build_rfaa_models'],
            ### build_homology_models --alphafold -r {active pdbs} -p ### build refined structures for new G prot coupled structures
            ['build_homology_models_zip', {'proc': options['proc']}],
            ['build_homology_models_zip', {'proc': options['proc'], 'c': True}],
            ['foldseek_db', {'proc': options['proc']}],
            ['build_release_notes'],
        ]

        if options['phase']:
            if options['phase']==1:
                commands = phase1
            elif options['phase']==2:
                commands = phase2
            elif options['phase']==3:
                commands = phase3
        else:
            commands = phase1+phase2+phase3

        # The tests of the ligand import code run first, before anything is written.
        commands = ligand_imports.with_tests(commands)
        ligand_imports.check_deliveries(options, [c[0] for c in commands])

        for c in commands:
            print('{} Running {}'.format(
                datetime.datetime.strftime(datetime.datetime.now(), '%Y-%m-%d %H:%M:%S'), c[0]))
            if len(c) == 2:
                call_command(c[0], **c[1])
            elif len(c) == 3:
                call_command(c[0], *c[1], **c[2])
            else:
                call_command(c[0])

        print('{} Build completed'.format(datetime.datetime.strftime(
            datetime.datetime.now(), '%Y-%m-%d %H:%M:%S')))
