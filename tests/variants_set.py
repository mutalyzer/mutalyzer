M2_TESTS = [
    {
        "keywords": [
            "M2: test_deletion_in_frame",
            "Simple in-frame deletion should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_163del",
        "input": "NG_007485.1(NM_000077.4):c.161_163del",
        "normalized": "NG_007485.1(NM_000077.4):c.161_163del",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.161_163del",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_206del",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69delinsGlu)",
            ),
        },
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54_Gly55delinsSer)",
        # "AL449423.14(CDKN2A_i001):p.(Met54_Gly55delinsSer)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_insertion_in_frame",
            "Simple in-frame insertion should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162insATC",
        "input": "NG_007485.1(NM_000077.4):c.161_162insATC",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162insATC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.161_162insATC",
        "genomic": "NG_007485.1:g.28294_28295insATC",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205insATC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69insIle)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444insGAT"],
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsIleSer)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsIleSer)"
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_insertion_list_in_frame",
            "Simple in-frame insertion should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
            "input not for test_description_to_model_to_description",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162insATC",
        "input": "NG_007485.1(NM_000077.4):c.161_162ins[ATC]",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162insATC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.161_162insATC",
        "genomic": "NG_007485.1:g.28294_28295insATC",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205insATC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69insIle)",
            ),
        },
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsIleSer)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsIleSer)"
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444insGAT"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_insertion_in_frame",
            "Simple in-frame deletion/insertion should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162delinsATCCC",
        "input": "NG_007485.1(NM_000077.4):c.161_162delinsATCCC",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162delinsATCCC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.[160dup;162delinsC[3]]",
        "genomic": "NG_007485.1:g.28294_28295delinsATCCC",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205delinsATCCC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69delinsGluSerArg)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444delinsGGGAT"],
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsAsnPro)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsAsnPro)"
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_insertion_list_in_frame",
            "Simple in-frame deletion-insertion of a list should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
            "input not for test_description_to_model_to_description",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162delins[ATCCC]",
        "input": "NG_007485.1(NM_000077.4):c.161_162delins[ATCCC]",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162delinsATCCC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.[160dup;162delinsC[3]]",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205delinsATCCC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69delinsGluSerArg)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444delinsGGGAT"],
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsAsnPro)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsAsnPro)"
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_insertion_in_frame_complete",
            "Simple in-frame deletion-insertion of a list should give a simple description on protein level.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162delTGinsATCCC",
        "input": "NG_007485.1(NM_000077.4):c.161_162delTGinsATCCC",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162delinsATCCC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.[160dup;162delinsC[3]]",
        "genomic": "NG_007485.1:g.28294_28295delinsATCCC",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205delinsATCCC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69delinsGluSerArg)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444delinsGGGAT"],
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsAsnPro)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsAsnPro)"
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_insertion_list_in_frame_complete",
            "Simple in-frame deletion-insertion of a list should give a simple description on protein level, also with the optional deleted sequence argument.",
            "Switched from AL449423.14 to NG_007485.1 and from CDKN2A_v001 to NM_000077.4",
            "input not for test_description_to_model_to_description",
        ],
        # "input": "AL449423.14(CDKN2A_v001):c.161_162delTGinsATCCC",
        "input": "NG_007485.1(NM_000077.4):c.161_162delTGins[ATCCC]",
        "normalized": "NG_007485.1(NM_000077.4):c.161_162delinsATCCC",
        "normalized_alt": "NG_007485.1(NM_000077.4):c.[160dup;162delinsC[3]]",
        "genomic": "NG_007485.1:g.28294_28295delinsATCCC",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.204_205delinsATCCC",
                "NG_007485.1(NP_478102.2):p.(Asp68_Gly69delinsGluSerArg)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+3443_616+3444delinsGGGAT"],
        "protein_description": "NG_007485.1(NP_000068.1):p.(Met54delinsAsnPro)",
        # "AL449423.14(CDKN2A_i001):p.(Met54delinsAsnPro)"
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_est_warning_nm_est",
            "M2: Warning for EST positioning on NM reference.",
            "Switch to info on coordinate system correction.",
        ],
        "input": "NM_003002.2:274del",
        "normalized": "NM_003002.2:c.274del",
        "normalized_alt": "NM_003002.2:c.273_274G[1]",
        "infos": [
            "ICORRECTEDCOORDINATESYSTEM",
            "IWHOLETRANSCRIPTEXON",
            "IMRNAGENOMICTIP",
        ],
        "to_test": True,
    },
    # test_no_est_warning_nm_c: no longer relevant ?
    # test_no_est_warning_nm_n: no longer relevant ?
    {
        "keywords": [
            "M2: test_est_warning_ng_est",
            "M2: Warning for EST positioning on NG reference.",
            "Switch to info on coordinate system correction and other reference ID.",
        ],
        "input": "NG_012337.1:128del",
        "normalized": "NG_012337.1:g.128del",
        "normalized_alt": "NG_012337.1:g.128del",
        "infos": ["ICORRECTEDCOORDINATESYSTEM"],
        "to_test": True,
    },
    # test_no_est_warning_ng_g: no longer relevant ?
    # test_no_est_warning_est_est: no longer relevant ?
    {
        "keywords": [
            "M2: test_roll",
            "M2: Just a variant where we should roll.",
        ],
        "input": "NM_003002.2:c.273del",
        "normalized": "NM_003002.2:c.274del",
        "normalized_alt": "NM_003002.2:c.273_274G[1]",
        "protein_description": "NM_003002.2(NP_002993.1):p.(Asp92ThrfsTer43)",
        "infos": ["IWHOLETRANSCRIPTEXON", "IMRNAGENOMICTIP"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_no_roll",
            "M2: Just a variant where we cannot roll.",
        ],
        "input": "NM_003002.2:c.274del",
        "normalized": "NM_003002.2:c.274del",
        "normalized_alt": "NM_003002.2:c.273_274G[1]",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_no_roll_splice",
            "M2: Here we can roll but should not, because it is over a splice site.",
            # TODO: In M3 a coordinate system mismatch error is raised.
            # TODO: In any case in M3 we do roll. Should we?
        ],
        "input": "NM_000088.3:g.459del",
        "normalized": "",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_partial_roll_splice",
            "M2: Here we can roll two positions, but should roll only one because otherwise it is over a splice site.",
            # TODO: Check previous.
        ],
        "input": "NM_000088.3:g.494del",
        "normalized": "",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_roll_after_splice",
            "M2: Here we can roll and should, we stay in the same exon.",
            # TODO: Check previous.
        ],
        "input": "NM_000088.3:g.460del",
        "normalized": "NM_000088.3:n.460del",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_roll_both_ins",
            """M2:
            Insertion that rolls should not use the same inserted sequence in
            descriptions on forward and reverse strands.
            Here we have the following situation on the forward strand:
                                      4812 (genomic)
                                        |
                CCGCACCTGTGCAGTAAACTGCGCCTTCTGCTGCTCGGCGGCCACCAGGC
            Now, an insertion of TAC after 65470 should be rolled to an insertion
            of ACT after 65471:

                CCGCACCTGTGCAGTAAACTGCGCC --- TTCTGCTGCTCGGCGGCCACCAGGC
                CCGCACCTGTGCAGTAAACTGCGCC TAC TTCTGCTGCTCGGCGGCCACCAGGC  =>

                CCCGCACCTGTGCAGTAAACTGCGC --- CTTCTGCTGCTCGGCGGCCACCAGG
                CCCGCACCTGTGCAGTAAACTGCGC CTA CTTCTGCTGCTCGGCGGCCACCAGG
            However, in NM_012459.2 (on the reverse strand), this insertion should
            roll the other direction and the inserted sequence should be the reverse
            complement of CTA, which is TAG, and not that of ACT, which is AGT.
            The next test (test_roll_reverse_ins) tests the situation for an input
            of AL449423.14:g.65471_65472insACT, where only the reverse roll should
            be done.
            """,
            "Switched from AL449423.14 to NG_012337.1 and updated locations.",
        ],
        # "input": "AL449423.14:g.65470_65471insTAC",
        "input": "NG_012337.1:g.4812_4813insTAC",
        "normalized": "NG_012337.1:g.4813_4814insACT",
        "normalized_alt": "NG_012337.1:g.4813_4814insACT",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*3687_*3688insACT",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*3687_*3688insACT",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3687_*3688insACT",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3687_*3688insACT",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_roll_reverse_ins",
            """M2:
            Insertion that rolls on the reverse strand should not use the same
            inserted sequence in descriptions on forward and reverse strands.
            """,
            "Switched from AL449423.14 to NG_007485.1 and updated locations."
            "Note that the noncoding description is on the reverse strand",
        ],
        # "input": "AL449423.14:g.65471_65472insACT",
        "input": "NG_007485.1:g.5479_5480insACT",
        "normalized": "NG_007485.1:g.5479_5480insACT",
        "normalized_alt": "NG_007485.1:g.5479_5480insACT",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.193+126_193+127insACT",
                "NG_007485.1(NP_478102.2):p.(=)",
            ),
            (
                "NG_007485.1(NM_000077.4):c.-19186_-19185insACT",
                "NG_007485.1(NP_000068.1):p.(=)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+26260_616+26261insTAG"],
        "to_test": True,
    },
    # test_roll_message_forward: switch to check the shift amount?
    # test_roll_message_reverse: switch to check the shift amount?
    {
        "keywords": [
            "M2: test_ins_cds_start",
            "M2: Insertion on CDS start boundary should not be included in CDS.",
        ],
        "input": "NM_000143.3:c.-1_1insCAT",
        "normalized": "NM_000143.3:c.-1_1insCAT",
        "normalized_alt": "NM_000143.3:c.-1_1insCAT",
        "protein_description": "NM_000143.3(NP_000134.2):p.(=)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_cds_start_after",
            "M2: Insertion after CDS start boundary should be included in CDS.",
        ],
        "input": "NM_000143.3:c.1_2insCAT",
        "normalized": "NM_000143.3:c.1_2insCAT",
        "normalized_alt": "NM_000143.3:c.1_2insCAT",
        "protein_description": "NM_000143.3(NP_000134.2):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_splice_site",
            "M2: Deletion hitting one splice site should not do a protein prediction.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.632-5_670del",
        "normalized": "NG_012772.1(NM_000059.3):c.632-5_670del",
        "normalized_alt": "NG_012772.1(NM_000059.3):c.632-5_670del",
        "genomic": "NG_012772.1:g.18959_19002del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_exon",
            "M2: Deletion of an entire exon should be possible.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.632-5_681+7del",
        "normalized": "NG_012772.1(NM_000059.3):c.632-5_681+7del",
        "normalized_alt": "NG_012772.1(NM_000059.3):c.632-5_681+7del",
        "genomic": "NG_012772.1:g.18959_19020del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_exon_exact",
            "M2: Deletion of exactly an exon should be possible.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.632_681del",
        "normalized": "NG_012772.1(NM_000059.3):c.632_681del",
        "normalized_alt": "NG_012772.1(NM_000059.3):c.632_681del",
        "protein_description": "NG_012772.1(NP_000050.2):p.(Val211GlufsTer10)",
        # TODO: Add splice site warning?
        "to_test": True,
    },
    {
        "keywords": [
            "M2:  test_del_exon_in_frame",
            """M2:
            Deletion of an entire exon with length a triplicate should give a
            proteine product with just this deletion (and possibly substitutions
            directly before and after).
            NG_012772.1(BRCA2_v001):c.68-7_316+7del is such a variant, since
            positions 68 through 316 are exactly one exon and (316-68+1)/3 = 83.
            """,
        ],
        "input": "NG_012772.1(BRCA2_v001):c.68-7_316+7del",
        "normalized": "NG_012772.1(NM_000059.3):c.68-7_316+7del",
        "normalized_alt": "NG_012772.1(NM_000059.3):c.68-7_316+7del",
        "genomic": "NG_012772.1:g.8591_8853del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_exons",
            "M2: Deletion of two entire exons should be possible.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.632-5_793+7del",
        "normalized": "NG_012772.1(NM_000059.3):c.632-5_793+7del",
        # "normalized_alt": "NG_012772.1(NM_000059.3):c.632-5_793+7del",
        "genomic": "NG_012772.1:g.18959_20558del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2:  test_del_intron",
            "M2: Deletion of an entire intron should be possible (fusion of remaining exonic parts).",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.622_674del",
        "normalized": "NG_012772.1(NM_000059.3):c.622_674del",
        # "normalized_alt": "NG_012772.1(NM_000059.3):c.622_674del",
        "genomic": "NG_012772.1:g.16125_19006del",
        "protein_description": "NG_012772.1(NP_000050.2):p.(Val208TyrfsTer3)",
        # TODO: Add splice site warning?
        "to_test": True,
    },
    {
        "keywords": [
            "M2:  test_del_intron_exact",
            "M2: Deletion of exactly an intron should be possible (fusion of flanking exons).",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.681+1_682-1del",
        "normalized": "NG_012772.1(NM_000059.3):c.681+1_682-1del",
        "genomic": "NG_012772.1:g.19014_20439del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_intron_in_frame",
            "M2: Deletion of an entire intron should be possible (fusion of remaining exonic parts).",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.622_672del",
        "normalized": "NG_012772.1(NM_000059.3):c.622_672del",
        "genomic": "NG_012772.1:g.16125_19004del",
        "protein_description": "NG_012772.1(NP_000050.2):p.(Val208_Asp224del)",
        # TODO: Add splice site warning?
        "to_test": True,
    },
    {
        "keywords": [
            "M2: del_exon_unknown_offsets",
            "Deletion of an entire exon with unknown offsets should be possible.",
            "To be implemented.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.632-?_681+?del",
        "normalized": "NG_012772.1(NM_000059.3):c.632-?_681+?del",
        "genomic": "NG_012772.1:g.(17550_19725)del",
        "protein_description": "NG_012772.1(NP_000050.2):p.(Val211GlufsTer10)",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_del_exon_unknown_offsets_in_frame",
            """M2:
            Deletion of an entire exon with unknown offsets and length a
            triplicate should give a proteine product with just this deletion
            (and possibly substitutions directly before and after).
            NG_012772.1(BRCA2_v001):c.68-?_316+?del is such a variant, since
            positions 68 through 316 are exactly one exon and (316-68+1)/3 = 83.
            """,
        ],
        # M2: Genomic positions should be centered in flanking introns and unsure],
        # M2: Todo: .c notation should still be c.632-?_681+?del, but what about other transcripts?
        "input": "NG_012772.1(BRCA2_v001):c.68-?_316+?del",
        "normalized": "NG_012772.1(NM_000059.3):c.68-?_316+?del",
        "genomic": "NG_012772.1:g.(7324_11720)del",
        "protein_description": "NG_012772.1(NP_000050.2):p.(Asp23_Leu105del)",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_del_exon_unknown_offsets_composed",
            "M2: Deletion of an entire exon with unknown offsets and another "
            "composed variant with exact positioning should be possible.",
        ],
        "input": "NG_012772.1(BRCA2_v001):c.[632-?_681+?del;681+4del]",
        "normalized": "NG_012772.1(NM_000059.3):c.[632-?_681+?del;681+4del]",
        "genomic": "NG_012772.1:g.[(17550_19725)del;19017del]",
        "coding_protein_descriptions": {
            (
                "NG_012772.1(NM_000059.3):c.[632-?_681+?del;681+4del]",
                "NG_012772.1(NP_000050.2):p.?",
            )
        },
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_del_exon_unknown_offsets_reverse",
            "M2: Deletion of an entire exon with unknown offsets should be "
            "possible, also on the reverse strand.",
            # TODO
            "To be adapted and implemented",
        ],
        "input": "AL449423.14(CDKN2A_v001):c.151-?_457+?del",
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_del_exon_transcript_reference",
            """M2:
            Deletion of entire exon on a transcript reference should remove the
            expected splice sites (only that of the deleted exon), and not those
            of the flanking exons (as would happen using the mechanism for genomic
            references).
            """,
        ],
        "input": "NM_000143.3:c.739_904del",
        "normalized": "NM_000143.3:c.739_904del",
        "protein_description": "NM_000143.3(NP_000134.2):p.(Glu247AlafsTer27)",
        # TODO: Add splice site warning?
        # TODO: M2 message: Sequence "GAATTT [154bp] TTACAG" at position
        #  802_967 was not corrected to "AATTTA [154bp] TACAGG" at position
        #  803_968, since they reside in different exons.
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_ins_seq",
            "M2: Insertion of a sequence.",
        ],
        "input": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_reverse",
            "M2: Insertion of a sequence on reverse strand.",
            "Transcripts mismatch between genbank and gff3.",
        ],
        "input": "NG_012337.1(TIMM8B_v001):c.12_13insGATC",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "genomic": "NG_012337.1:g.4911_4912insATCG",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ser5AspfsTer21)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range",
            "M2: Insertion of a range.",
        ],
        "input": "NG_008939.1:g.5207_5208ins4300_4320",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_inv",
            "M2: Insertion of an inverse range.",
        ],
        "input": "NG_008939.1:g.5207_5208ins4300_4320inv",
        "normalized": "NG_008939.1:g.5207_5208insGCCAGATAATGAGCACAGGAC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGCCAGATAATGAGCACAGGAC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGCCAGATAATGAGCACAGGAC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Leu539delinsAlaArg)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_list",
            "M2: Insertion of a sequence as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5208ins[GTCCTGTGCTCATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_list_reverse",
            "M2: Insertion of a sequence as a list on reverse strand.",
            "Transcripts mismatch between genbank and gff3.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_012337.1(TIMM8B_v001):c.12_13ins[GATC]",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "genomic": "NG_012337.1:g.4911_4912insATCG",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ser5AspfsTer21)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_list",
            "M2: Insertion of a range as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4320]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_inv_list",
            "M2: Insertion of an inverse range as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4320inv]",
        "normalized": "NG_008939.1:g.5207_5208insGCCAGATAATGAGCACAGGAC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGCCAGATAATGAGCACAGGAC",
        "genomic": "NG_008939.1:g.5207_5208insGCCAGATAATGAGCACAGGAC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGCCAGATAATGAGCACAGGAC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Leu539delinsAlaArg)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_seq",
            "M2: Insertion of two sequences.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[GTCCTGTGCTC;ATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_seq_reverse",
            "M2: Insertion of two sequences on reverse strand.",
        ],
        "input": "NG_012337.1(TIMM8B_v001):c.12_13ins[TTT;GATC]",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13insTTTGATC",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.12_13insTTTGATC",
        "genomic": "NG_012337.1:g.4911_4912insATCAAAG",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ser5PhefsTer22)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_range",
            "M2: Insertion of two ranges.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4309;4310_4320]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_range_inv",
            "M2: Insertion of a range and an inverse range.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4309;4310_4320inv]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTGCCAGATAATG",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysCysGlnIleMet)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_range",
            "M2: Insertion of a sequence and a range.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[GTCCTGTGCT;4310_4320]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_range_inv",
            "M2: Insertion of a sequence and an inverse range.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[GTCCTGTGCT;4310_4320inv]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTGCCAGATAATG",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTGCCAGATAATG",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysCysGlnIleMet)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_seq",
            "M2: Insertion of a range and a sequence.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4309;CATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_inv_seq",
            "M2: Insertion of an inverse range and a sequence.",
        ],
        "input": "NG_008939.1:g.5207_5208ins[4300_4309inv;CATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5208insAGCACAGGACCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.5207_5208insAGCACAGGACCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insAGCACAGGACCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_157insAGCACAGGACCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insSerThrGlyProLeuSerGly)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_coding",
            "M2: Insertion of a sequence (coding).",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_list_coding",
            "M2: Insertion of a sequence as a list (coding).",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins[GTCCTGTGCTCATTATCTGGC]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_seq_seq_coding",
            "M2: Insertion of two sequences (coding).",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins[GTCCTGTGCTC;ATTATCTGGC]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.156_157insGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5208insGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Gln52_Arg53insValLeuCysSerLeuSerGly)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_coding",
            "M2: Insertion of a range (coding).",
            "Updated, since M3 supports this insertion.",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins180_188",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157ins180_188",
        # "normalized_alt": "NG_008939.1(NM_000532.5):c.156_157ins180_188",
        "genomic": "NG_008939.1:g.5207_5208ins5231_10536",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53AlafsTer5)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_inv_coding",
            "M2: Insertion of an inverse range (coding).",
            "Updated, since M3 supports this insertion.",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins180_188inv",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157ins180_188inv",
        "genomic": "NG_008939.1:g.5207_5208ins5231_10536inv",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53PhefsTer11)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_list_coding",
            "M2: Insertion of a range as a list (coding).",
            "Updated, since M3 supports this insertion.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins[180_188]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157ins180_188",
        "genomic": "NG_008939.1:g.5207_5208ins5231_10536",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53AlafsTer5)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ins_range_inv_list_coding",
            "M2: Insertion of an inverse range as a list (coding).",
            "Updated, since M3 supports this insertion.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_157ins[180_188inv]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_157ins180_188inv",
        "genomic": "NG_008939.1:g.5207_5208ins5231_10536inv",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53PhefsTer11)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq",
            "M2: Insertion-deletion of a sequence.",
        ],
        "input": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range",
            "M2: Insertion-deletion of a range.",
        ],
        "input": "NG_008939.1:g.5207_5212delins4300_4320",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv",
            "M2: Insertion-deletion of an inverse range.",
        ],
        "input": "NG_008939.1:g.5207_5212delins4300_4320inv",
        "normalized": "NG_008939.1:g.5207_5212delinsGCCAGATAATGAGCACAGGAC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGCCAGATAATGA;5210_5211insA;5212delinsAGGAC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGCCAGATAATGAGCACAGGAC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGCCAGATAATGAGCACAGGAC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsProAspAsnGluHisArgThr)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_list",
            "M2: Insertion-deletion of a sequence as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5212delins[GTCCTGTGCTCATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_list",
            "M2: Insertion-deletion of a range as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4320]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv_list",
            "M2: Insertion-deletion of an inverse range as a list.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4320inv]",
        "normalized": "NG_008939.1:g.5207_5212delinsGCCAGATAATGAGCACAGGAC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGCCAGATAATGA;5210_5211insA;5212delinsAGGAC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGCCAGATAATGAGCACAGGAC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGCCAGATAATGAGCACAGGAC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsProAspAsnGluHisArgThr)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_seq",
            "M2: Insertion-deletion of two sequences.",
        ],
        "input": "NG_008939.1:g.5207_5212delins[GTCCTGTGCT;CATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_range",
            "M2: Insertion-deletion of two ranges.",
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4309;4310_4320]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv_range",
            """M2:
            Insertion-deletion of an inverse range and a range.
            Note that the delins is also shortened by one position here.
            """,
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4309inv;4310_4320]",
        "normalized": "NG_008939.1:g.5208_5212delinsGCACAGGACCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5208_5209delinsGCACAGGA;5212delinsATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.157_161delinsGCACAGGACCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsAlaGlnAspHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_range",
            "M2: Insertion-deletion of a sequence and a range.",
        ],
        "input": "NG_008939.1:g.5207_5212delins[GTCCTGTGCT;4310_4320]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_range_inv",
            """M2:
            Insertion-deletion of a sequence and an inverse range.
            Note that the delins is also shortened by one position here.
            """,
        ],
        "input": "NG_008939.1:g.5207_5212delins[GTCCTGTGCT;4310_4320inv]",
        "normalized": "NG_008939.1:g.5207_5211delinsGTCCTGTGCTGCCAGATAAT",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGTGCT;5211_5212insAGATAAT]",
        "genomic": "NG_008939.1:g.5207_5211delinsGTCCTGTGCTGCCAGATAAT",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_160delinsGTCCTGTGCTGCCAGATAAT",
                "NG_008939.1(NP_000523.2):p.(Arg53_Leu539delinsSerCysAlaAlaArg)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_seq",
            "M2: Insertion-deletion of a range and a sequence.",
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4309;CATTATCTGGC]",
        "normalized": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5207_5208delinsGTCCTGT;5211_5212delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv_seq",
            """M2:
            Insertion-deletion of an inverse range and a sequence.
            Note that the delins is also shortened by one position here.
            """,
        ],
        "input": "NG_008939.1:g.5207_5212delins[4300_4309inv;CATTATCTGGC]",
        "normalized": "NG_008939.1:g.5208_5212delinsGCACAGGACCATTATCTGGC",
        "normalized_alt": "NG_008939.1:g.[5208_5209delinsGCACAGGA;5212delinsATTATCTGGC]",
        "genomic": "NG_008939.1:g.5208_5212delinsGCACAGGACCATTATCTGGC",
        "coding_protein_descriptions": {
            (
                "NG_008939.1(NM_000532.5):c.157_161delinsGCACAGGACCATTATCTGGC",
                "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsAlaGlnAspHisTyrLeuAla)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_coding",
            "M2: Insertion-deletion of a sequence (coding).",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
        "normalized": "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.[156_157delinsGTCCTGT;160_161delinsTCATTATCTGGC]",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_list_coding",
            "M2: Insertion-deletion of a sequence as a list (coding).",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins[GTCCTGTGCTCATTATCTGGC]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_seq_seq_coding",
            "M2: Insertion-deletion of two sequences (coding).",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins[GTCCTGTGCT;CATTATCTGGC]",
        "normalized": "NG_008939.1(NM_000532.5):c.156_161delinsGTCCTGTGCTCATTATCTGGC",
        "genomic": "NG_008939.1:g.5207_5212delinsGTCCTGTGCTCATTATCTGGC",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Arg53_Arg54delinsSerCysAlaHisTyrLeuAla)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_coding",
            "M2: Insertion-deletion of a range (coding).",
            "Updated, since M3 supports this insertion.",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins180_188",
        "normalized": "NG_008939.1(NM_000532.5):c.[155_156ins180_183+69;156_161inv;161_162ins183+76_188]",
        "genomic": "NG_008939.1:g.[5206_5207ins5231_5303;5207_5212inv;5212_5213ins5310_10536]",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv_coding",
            "M2: Insertion-deletion of an inverse range (coding).",
            "Updated, since M3 supports this insertion.",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins180_188inv",
        "normalized": "NG_008939.1(NM_000532.5):c.[155_156ins183+76_188inv;161_162ins180_183+69inv]",
        "genomic": "NG_008939.1:g.[5206_5207ins5310_10536inv;5212_5213ins5231_5303inv]",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_list_coding",
            "M2: Insertion-deletion of a range as a list (coding).",
            "Updated, since M3 supports this insertion.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins[180_188]",
        "normalized": "NG_008939.1(NM_000532.5):c.[155_156ins180_183+69;156_161inv;161_162ins183+76_188]",
        "genomic": "NG_008939.1:g.[5206_5207ins5231_5303;5207_5212inv;5212_5213ins5310_10536]",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_inv_list_coding",
            "M2: Insertion-deletion of an inverse range as a list (coding).",
            "Updated, since M3 supports this insertion.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "NG_008939.1(PCCB_v001):c.156_161delins[180_188inv]",
        "normalized": "NG_008939.1(NM_000532.5):c.[155_156ins183+76_188inv;161_162ins180_183+69inv]",
        "genomic": "NG_008939.1:g.[5206_5207ins5310_10536inv;5212_5213ins5231_5303inv]",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_no_reference",
            "M2: Variant description without a reference.",
            "M2 error ENOREF: No reference sequence given.",
            "input not for test_description_to_model_to_description",
        ],
        "input": "g.244355733del",
        "errors": ["ESYNTAXUEOF"],
        "to_test": True,
    },
    # test_chromosomal_positions: seems like a position convert test?
    # test_ex_notation: not supported in M3
    {
        "keywords": [
            "M2: test_lrg_reference",
            "M2: We should be able to use LRG reference sequence without error.",
        ],
        "input": "LRG_1t1:c.266G>T",
        "normalized": "LRG_1t1:c.266G>T",  # TODO: check if OK.
        "normalized_alt": "LRG_1t1:c.266G>T",
        "genomic": "LRG_1:g.6855G>T",
        "protein_description": "LRG_1p1:p.(Gly89Val)",
        "infos": ["ICORRECTEDLRGREFERENCE", "ILRGWARNING"],
        "to_test": True,
    },
    # test_gi_reference_plain: gi numbers not supported in M3.
    # Reference ids that are not RefSeq accessions (tests/data/assembly_index, synthetic).
    {
        "keywords": ["reference", "chromosome name"],
        "input": "chr11:g.100del",
        "errors": ["ECHROMOSOMEASREFERENCEID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "chromosome name", "not a GI number"],
        "input": "7:g.100A>G",
        "errors": ["ECHROMOSOMEASREFERENCEID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "UCSC sequence name"],
        "input": "chr11_TEST0001v1_fix:g.4C>T",
        "normalized": "NG_012337.1:g.4C>T",
        "infos": ["ISEQUENCENAMETOID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "GRC sequence name"],
        "input": "HG0000_TEST_PATCH:g.4C>T",
        "normalized": "NG_012337.1:g.4C>T",
        "infos": ["ISEQUENCENAMETOID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "assembly", "UCSC sequence name"],
        "input": "GRCh38(chr11_TEST0001v1_fix):g.4C>T",
        "normalized": "NG_012337.1:g.4C>T",
        "infos": ["ASSEMBLY_CHROMOSOME_TO_ID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "assembly", "GenBank accession whose sequence also has a RefSeq accession: kept"],
        "input": "GRCh38(L78833.1):g.100del",
        "normalized": "L78833.1:g.100del",
        "infos": ["ASSEMBLY_CHROMOSOME_TO_ID", "IREFSEQAVAILABLE"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "GenBank accession whose sequence also has a RefSeq accession, lower case"],
        "input": "l78833.1:g.100del",
        "normalized": "L78833.1:g.100del",
        "infos": ["ICORRECTEDREFERENCEID", "IREFSEQAVAILABLE"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "GenBank accession without a RefSeq accession for its sequence, lower case"],
        "input": "kj082064.1:g.100del",
        "normalized": "KJ082064.1:g.100del",
        "infos": ["ICORRECTEDREFERENCEID"],
        "to_test": True,
    },
    {
        "keywords": ["reference", "GenBank accession whose sequence also has a RefSeq accession"],
        "input": "L78833.1:g.100del",
        "normalized": "L78833.1:g.100del",
        "infos": ["IREFSEQAVAILABLE"],
        "to_test": True,
    },
    # test_gi_reference_prefix:
    # test_gi_reference_prefix_colon:
    {
        "keywords": [
            "M2: test_nop_nm",
            "M2: Variant on NM without effect should be described as '='.",
        ],
        "input": "NM_002001.2:c.1_3delinsATG",
        "normalized": "NM_002001.2:c.=",
        "normalized_alt": "NM_002001.2:c.=",
        "to_test": True,
    },
    # test_nop_ud: no UDs in M3.
    # test_ud_reverse_sequence:
    # test_ud_forward_sequence:
    # test_ud_reverse_range:
    # test_ud_forward_range:
    # test_ud_reverse_del_length:
    # test_ud_reverse_roll:
    # test_ud_forward_roll:
    {
        "keywords": [
            "M2: t1est_deletion_with_sequence_forward_genomic",
            "M2: Specify the deleted sequence in a deletion.",
            "Switched from AL449423.14 to NG_007485.1 with other locations.",
        ],
        # "input": "AL449423.14:g.65471_65472delTC",
        "input": "NG_007485.1:g.5350_5352delCCA",
        "normalized": "NG_007485.1:g.5350_5352del",
        "normalized_alt": "NG_007485.1:g.5350_5352del",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.190_192del",
                "NG_007485.1(NP_478102.2):p.(Pro64del)",
            ),
            (
                "NG_007485.1(NM_000077.4):c.-19315_-19313del",
                "NG_007485.1(NP_000068.1):p.(=)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_with_length_forward_genomic",
            "M2: Specify the deleted sequence length in a deletion.",
            "Switched from AL449423.14 to NG_007485.1 with other locations.",
        ],
        "input": "NG_007485.1:g.5350_5352del3",
        "normalized": "NG_007485.1:g.5350_5352del",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_058195.3):c.190_192del",
                "NG_007485.1(NP_478102.2):p.(Pro64del)",
            )
        },
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_with_sequence_reverse_coding",
            "M2: Specify the deleted sequence in a deletion on the reverse strand.",
            "Switched from AL449423.14 to NG_012337.1.",
        ],
        "input": "NG_012337.1(NM_012459.2):c.12_13delCA",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13del",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.10_13CA[1]",
        "genomic": "NG_012337.1:g.4913_4914del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_with_length_reverse_coding",
            "M2: Specify the deleted sequence length in a deletion on the reverse strand.",
            "Switched from AL449423.14 to NG_012337.1.",
        ],
        "input": "NG_012337.1(NM_012459.2):c.12_13del2",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13del",
        "genomic": "NG_012337.1:g.4913_4914del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_with_sequence_reverse_ng_coding",
            "M2: Specify the deleted sequence in a deletion on the reverse strand using a genomic reference.",
            "Note: NM_000532.5 is not on the reverse strand.",
        ],
        "input": "NG_008939.1:c.155_157delAAC",
        "normalized": "NG_008939.1(NM_000532.5):c.155_157del",
        "genomic": "NG_008939.1:g.5206_5208del",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Gln52del)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_deletion_with_length_reverse_ng_coding",
            "M2: Specify the deleted sequence length in a deletion on the reverse strand using a genomic reference.",
            "Note: NM_000532.5 is not on the reverse strand.",
        ],
        "input": "NG_008939.1:c.155_157del3",
        "normalized": "NG_008939.1(NM_000532.5):c.155_157del",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.155_157del",
        "genomic": "NG_008939.1:g.5206_5208del",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Gln52del)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_inversion",
            "M2: Inversion variant.",
            "Switched from AB026906.1 to NG_008939.1.",
        ],
        "input": "NG_008939.1:c.274_275inv",
        "normalized": "NG_008939.1(NM_000532.5):c.274_275inv",
        "normalized_alt": "NG_008939.1(NM_000532.5):c.274_275inv",
        "genomic": "NG_008939.1:g.10622_10623inv",
        "protein_description": "NG_008939.1(NP_000523.2):p.(Asp92Ser)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: delins_with_length",
            "Delins with explicit length of deleted sequence (bug #108).",
        ],
        "input": "NM_000193.2:c.108_109del2insG",
        "protein_description": "NM_000193.2(NP_000184.1):p.(Lys38SerfsTer2)",
        "to_test": True,
    },
    # test_protein_level_description: to be implemented.
    # test_protein_reference:
    # test_wnomrna_other: No equivalent reference found.
    # test_wnomrna:
    {
        "keywords": [
            "M2: test_mrna_ref_adjacent_exons_warn",
            "M2: Warning for mRNA reference where exons are not adjacent.",
            "M2: In L41870.1 exon 15 ends on 1558 and 16 starts on 1636.",
        ],
        "input": "L41870.1:c.1del",
        "normalized": "L41870.1:c.1del",
        "infos": [],  # TODO
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_mrna_ref_adjacent_exons_no_warn",
            "M2: No warning for mRNA reference where exons are adjacent.",
        ],
        "input": "NM_003002.2:c.1del",
        "normalized": "NM_003002.2:c.1del",
        "infos": [],  # TODO
        "to_test": False,
    },
    {
        "keywords": [
            "M2: test_fs_no_stop",
            "Frame shift yielding no stop codon should be described with "
            "uncertainty of the stop codon."
            "http://www.hgvs.org/mutnomen/FAQ.html#nostop",
        ],
        "input": "NM_001199.3:c.2188dup",
        "protein_description": "NM_001199.3(NP_001190.1):p.(Gln730ProfsTer?)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_ext_no_stop",
            "Extension yielding no stop codon should be described with "
            "uncertainty of the stop codon."
            "http://www.hgvs.org/mutnomen/FAQ.html#nostop",
        ],
        "input": "NM_000193.2:c.1388G>C",
        "protein_description": "NM_000193.2(NP_000184.1):p.(Ter463SerextTer?)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_fs_ext_no_stop",
            "Extension yielding no stop codon should be described with "
            "uncertainty of the stop codon."
            "http://www.hgvs.org/mutnomen/FAQ.html#nostop",
            "To be implemented.",
        ],
        "input": "NM_000193.2:c.1388_1389insC",
        "protein_description": "NM_000193.2(NP_000184.1):p.(Ter463CysextTer?)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_synonymous_p_is",
            "Synonymous mutation should yield a p.(=) description.",
            "Switched from AB026906.1 to NG_012337.1 and from SDHD_v001 to NM_003002.2",
        ],
        "input": "NG_012337.1(NM_003002.2):c.276C>T",
        # "AB026906.1(SDHD_v001):c.276C>T"
        "protein_description": "NG_012337.1(NP_002993.1):p.(=)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_synonymous_p_is_alt_start",
            "Synonymous mutation should yield a p.(=) description, also with an "
            "alternative start codon.",
        ],
        "input": "NM_024426.4:c.1107A>G",
        "protein_description": "NM_024426.4(NP_077744.3):p.(=)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon",
            "Mutation of start codon should yield a p.? description.",
            "Used NG_012337.1 instead of AB026906.1." "To be implemented.",
        ],
        # "input": "AB026906.1:c.1A>G",
        "input": "NG_012337.1(NM_003002.2):c.1A>G",
        "protein_description": "NG_012337.1(NP_002993.1):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon_alt_start",
            "Mutation of start codon should yield a p.? description, also with "
            "an alternative start codon.",
            "To be implemented.",
        ],
        "input": "NM_024426.4:c.1C>G",
        "protein_description": "NM_024426.4(NP_077744.3):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon_yield_start_p_is",
            "Silent mutation creating new start codon should yield a p.? "
            "description. The visualisation should also render the case for "
            "the new start codon.",
            "Used NG_012337.1 instead of AB026906.1." "To be implemented.",
        ],
        # "input": "AB026906.1:c.1A>T", # yields TTG start codon
        "input": "NG_012337.1(NM_003002.2):c.1A>T",  # yields TTG start codon
        "protein_description": "NG_012337.1(NP_002993.1):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon_alt_start_yield_start_p_is",
            "Silent mutation creating new start codon should yield a p.? "
            "description, also with an alternative start codon. The "
            "visualisation should also render the case for the new start codon.",
            "To be implemented.",
        ],
        "input": "NM_024426.4:c.1C>A",  # yields ATG start codon
        "protein_description": "NM_024426.4(NP_077744.3):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon_yield_start",
            "Mutation creating new start codon should yield a p.? description. "
            "The visualisation should also render the case for the new start "
            "codon.",
            "Used NG_012337.1 instead of AB026906.1." "To be implemented.",
        ],
        # "input": "AB026906.1:c.1_4delinsTTGA", # yields TTG start codon
        "input": "NG_012337.1(NM_003002.2):c.1_4delinsTTGA",
        # yields TTG start codon
        "protein_description": "NG_012337.1(NP_002993.1):p.?",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_start_codon_alt_start_yield_start",
            "Mutation creating new start codon should yield a p.? description, "
            "also with an alternative start codon. The visualisation should "
            "also render the new start codon.",
            "To be implemented.",
        ],
        "input": "NM_024426.4:c.1_4delinsATGA",  # yields ATG start codon
        "protein_description": "NM_024426.4(NP_077744.3):p.?",
        "to_test": True,
    },
    # test_legend_mrna_by_construction: No longer relevant?
    {
        "keywords": [
            "M2: test_protein_ext_stop",
            "Variant in stop codon where an alternative stop codon is found "
            "downstream in the RNA should yield `ext*P` where P is a position.",
        ],
        "input": "NM_000143.3:c.1531T>G",
        "protein_description": "NM_000143.3(NP_000134.2):p.(Ter511GlyextTer3)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_no_arg",
            "M2: Deletion without argument.",
        ],
        "input": "NM_000143.3:c.45del",
        "normalized": "NM_000143.3:c.45del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_seq",
            "M2: Deletion with sequence argument.",
        ],
        "input": "NM_000143.3:c.45delG",
        "normalized": "NM_000143.3:c.45del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_seq_enodna",
            "M2: Deletion with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.45delU",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_seq_eref",
            "M2: Deletion with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.45delT",
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_len",
            "M2: Deletion with length argument.",
        ],
        "input": "NM_000143.3:c.45del1",
        "normalized": "NM_000143.3:c.45del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_len_earglen",
            "M2: Deletion with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.45del4",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_no_arg",
            "M2: Range deletion without argument.",
        ],
        "input": "NM_000143.3:c.44_47del",
        "normalized": "NM_000143.3:c.44_47del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_seq",
            "M2: Range deletion with sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTGCG",
        "normalized": "NM_000143.3:c.44_47del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_seq_enodna",
            "M2: Range deletion with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTCUG",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_seq_eref",
            "M2: Range deletion with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTGGG",
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_len",
            "M2: Range deletion with length argument.",
        ],
        "input": "NM_000143.3:c.44_47del4",
        "normalized": "NM_000143.3:c.44_47del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_len_earglen",
            "M2: Range deletion with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.44_47del3",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_no_arg",
            "M2: Delins without argument.",
        ],
        "input": "NM_000143.3:c.45delinsATC",
        "normalized": "NM_000143.3:c.45delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_seq",
            "M2: Delins with sequence argument.",
        ],
        "input": "NM_000143.3:c.45delGinsATC",
        "normalized": "NM_000143.3:c.45delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_seq_enodna",
            "M2: Delins with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.45deluinsATC",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_seq_eref",
            "M2: Delins with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.45delTinsATC",
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_len",
            "M2: Delins with length argument.",
        ],
        "input": "NM_000143.3:c.45del1insATC",
        "normalized": "NM_000143.3:c.45delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_len_earglen",
            "M2: Delins with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.45del4insATC",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_no_arg",
            "M2: Range delins without argument.",
        ],
        "input": "NM_000143.3:c.44_47delinsATC",
        "normalized": "NM_000143.3:c.44_47delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_seq",
            "M2: Range delins with sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTGCGinsATC",
        "normalized": "NM_000143.3:c.44_47delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_seq_enodna",
            "M2: Range delins with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTCuGinsATC",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_seq_eref",
            "M2: Range delins with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47delTGGGinsATC",
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_len",
            "M2: Range delins with length argument.",
        ],
        "input": "NM_000143.3:c.44_47del4insATC",
        "normalized": "NM_000143.3:c.44_47delinsATC",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_len_earglen",
            "M2: Range delins with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.44_47del3insATC",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_no_arg",
            "M2: Duplication without argument.",
        ],
        "input": "NM_000143.3:c.45dup",
        "normalized": "NM_000143.3:c.45dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_seq",
            "M2: Duplication with sequence argument.",
        ],
        "input": "NM_000143.3:c.45dupG",
        "normalized": "NM_000143.3:c.45dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_seq_enodna",
            "M2: Duplication with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.45dupu",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_seq_eref",
            "M2: Duplication with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.45dupT",
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_len",
            "M2: Duplication with length argument.",
        ],
        "input": "NM_000143.3:c.45dup1",
        "normalized": "NM_000143.3:c.45dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_len_earglen",
            "M2: Duplication with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.45dup4",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_no_arg",
            "M2: Range duplication without argument.",
        ],
        "input": "NM_000143.3:c.44_47dup",
        "normalized": "NM_000143.3:c.44_47dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_seq",
            "M2: Range duplication with sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47dupTGCG",
        "normalized": "NM_000143.3:c.44_47dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_seq_enodna",
            "M2: Range duplication with non-DNA sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47dupTCuG",
        "errors": ["ENODNA"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_seq_eref",
            "M2: Range duplication with non-reference sequence argument.",
        ],
        "input": "NM_000143.3:c.44_47dupTGGG",
        "input_spdi": ["NM_000143.3:106:TGGG:TGCGTGCG"],
        "errors": ["ESEQUENCEMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_len",
            "M2: Range duplication with length argument.",
        ],
        "input": "NM_000143.3:c.44_47dup4",
        "input_spdi": ["NM_000143.3:106:4:TGCGTGCG", "NM_000143.3:106:TGCG:TGCGTGCG"],
        "normalized": "NM_000143.3:c.44_47dup",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_len_earglen",
            "M2: Range duplication with incorrect length argument.",
        ],
        "input": "NM_000143.3:c.44_47dup3",
        "errors": ["ELENGTHMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_arg_seq_reverse",
            "M2: Deletion with sequence argument (reverse strand).",
            "Switched from AL449423.14 to NG_012337.1",
        ],
        "input": "NG_012337.1(TIMM8B):c.12delC",
        "normalized": "NG_012337.1(NM_012459.2):c.12del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_del_range_arg_seq_reverse(",
            "M2: Range deletion with sequence argument (reverse strand).",
        ],
        "input": "NG_012337.1(TIMM8B):c.12_15delCAGC",
        "normalized": "NG_012337.1(NM_012459.2):c.12_15del",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_arg_seq_reverse",
            "M2: Delins with sequence argument (reverse strand).",
        ],
        "input": "NG_012337.1(TIMM8B):c.12delCinsAT",
        "normalized": "NG_012337.1(NM_012459.2):c.12delinsAT",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_delins_range_arg_seq_reverse",
            "M2: Range delins with sequence argument (reverse strand).",
        ],
        "input": "NG_012337.1(TIMM8B):c.12_15delCAGCinsTTT",
        "normalized": "NG_012337.1(NM_012459.2):c.12_15delinsTTT",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_arg_seq_reverse",
            "M2: Duplication with sequence argument (reverse strand).",
        ],
        "input": "NG_012337.1(TIMM8B):c.12dupC",
        "normalized": "NG_012337.1(NM_012459.2):c.12dup",
        "genomic": "NG_012337.1:g.4911dup",
        "coding_protein_descriptions": {
            ("NG_012337.1(NM_018195.3):c.*3785dup", "NG_012337.1(NP_060665.3):p.(=)"),
            (
                "NG_012337.1(NM_001082969.1):c.*3785dup",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3785dup",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ser5GlnfsTer20)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_dup_range_arg_seq_reverse",
            "M2: Range duplication with sequence argument (reverse strand).",
        ],
        "input": "NG_012337.1(TIMM8B):c.12_15dupCAGC",
        "normalized": "NG_012337.1(NM_012459.2):c.12_15dup",
        "genomic": "NG_012337.1:g.4908_4911dup",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*3782_*3785dup",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*3782_*3785dup",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3782_*3785dup",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Cys6GlnfsTer20)",
        "to_test": True,
    },
    {
        "keywords": [
            "M2: test_accno_as_transcript_variant",
            "M2: Test accession number as transcript variant identifier is accepted.",
        ],
        "input": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "normalized": "NG_012337.1(NM_012459.2):c.12_13insGATC",
        "genomic": "NG_012337.1:g.4911_4912insATCG",
        "to_test": True,
    },
    {
        "keywords": ["M2: `test_accno_as_transcript_variant` the error part"],
        "input": "NG_012337.1(DUMMYACCNO_9999.9):c.12_13insGATC",
        "errors": ["ENOSELECTORFOUND"],
        "to_test": True,
    },
    {
        "keywords": ["protein", "M2: similar to `accno_as_transcript_variant`"],
        "input": "NG_012337.1(NM_012459.2):c.4_5insGTA",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Arg2_Lys3insSer)",
        "to_test": True,
    },
    {
        "keywords": ["protein"],
        "input": "LRG_199t1:c.235_237delinsTAT",
        "genomic": "LRG_199:g.[499798A>T;499800G>T]",
        "normalized": "LRG_199t1:c.[235A>T;237G>T]",
        "protein_description": "LRG_199p1:p.(Lys79Tyr)",
        "to_test": True,
    },
    # All the IVS/EX tests are not any longer relevant.
]


TESTS = [
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "substitution",
        ],
        "input": "NG_012337.1:g.4C>T",
        "normalized": "NG_012337.1:g.4C>T",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "substitution",
            "predicted"
        ],
        "input": "NG_012337.1:g.(4C>T)",
        "normalized": "NG_012337.1:g.(4C>T)",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "deletion range",
        ],
        "input": "NG_017013.2:g.17013_17014del",
        "normalized": "NG_017013.2:g.17013_17014del",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "deletion insertion single range",
        ],
        "input": "NG_012337.1:g.4delins7_31",
        "normalized": "NG_012337.1:g.4delins7_31",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "duplication single",
        ],
        "input": "NG_017013.2:g.19258dup",
        "normalized": "NG_017013.2:g.19258dup",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "duplication range",
        ],
        "input": "NG_017013.2:g.16508_16509dup",
        "normalized": "NG_017013.2:g.16508_16509dup",
        "to_test": True,
    },
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "genomic reference",
            "NCBI",
            "g.",
            "single variant",
            "insertion single sequence",
        ],
        "input": "NG_012337.1:g.90_91insC",
        "normalized": "NG_012337.1:g.90_91insC",
        "to_test": True,
    },
    # ---------
    {
        "keywords": [
            "correct input",
            "no errors",
            "no warnings",
            "NCBI",
            "c.",
            "single variant",
            "substitution",
            "roll forward",
        ],
        "input": "NG_007485.1(NM_000077.4):c.274G>T",
        "normalized": "NG_007485.1(NM_000077.4):c.274G>T",
        "genomic": "NG_007485.1:g.28407G>T",
        "to_test": True,
    },
    # ---------
    {
        "keywords": [
            "corrected",
            "no errors",
            "warnings",
            "NCBI",
            "g.",
            "single variant",
            "deletion range",
            "roll forward",
        ],
        "input": "NG_012337.1:g.26_31del",
        "normalized": "NG_012337.1:g.29_34del",
        "warnings": "Deletion at position 26_31 was given, however, the HGVS "
        "notation prescribes that on the forward strand it should "
        "be at position 29_34.",
        "to_test": True,
    },
    {
        "keywords": [
            "corrected",
            "no errors",
            "warnings",
            "NCBI",
            "g.",
            "single variant",
            "deletion range",
            "roll forward",
        ],
        "input": "NG_017013.2:g.17011_17012del",
        "normalized": "NG_017013.2:g.17013_17014del",
        "to_test": True,
    },
    # ---------
    {
        "keywords": [],
        "input": "NG_017013.2:g.17415_17417delinsGCG",
        "normalized": "NG_017013.2:g.[17415C>G;17417A>G]",
        "genomic": "NG_017013.2:g.[17415C>G;17417A>G]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.17496_17497insAGCTGCTCAGATAGCGA",
        "normalized": "NG_017013.2:g.17496_17497ins[A;17481_17496]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.1_32772del",
        "normalized": "NG_017013.2:g.1_32772del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.[16985A>T;17013_17014del]",
        "normalized": "NG_017013.2:g.[16985A>T;17013_17014del]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.[16985A>T;17011_17012del]",
        "normalized": "NG_017013.2:g.[16985A>T;17013_17014del]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.17011_17012del",
        "normalized": "NG_017013.2:g.17013_17014del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.4delins7_50",
        "normalized": "NG_012337.1:g.[3_4insGGTT;5_6insACCATATCTCTACTTTGTGTTTATGTTTGTGTATGCATT]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.26_31del",
        "normalized": "NG_012337.1:g.29_34del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.100_200delins100_101",
        "normalized": "NG_012337.1:g.102_200del",
        "genomic": "NG_012337.1:g.102_200del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.17471_17471del",
        "normalized": "NG_017013.2:g.17471del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.18748_18750delinsCAT",
        "normalized": "NG_017013.2:g.18749G>A",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_017013.2:g.17394_17395insC",
        "normalized": "NG_017013.2:g.17394dup",
        "genomic": "NG_017013.2:g.17394dup",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.274G>T",
        "normalized": "NG_012337.1(NM_003002.2):c.274G>T",
        "genomic": "NG_012337.1:g.7125G>T",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.1del",
        "normalized": "NG_012337.1(NM_003002.2):c.1del",
        "genomic": "NG_012337.1:g.5062del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.-1del",
        "normalized": "NG_012337.1(NM_003002.2):c.-1del",
        "genomic": "NG_012337.1:g.5061del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.52+1del",
        "normalized": "NG_012337.1(NM_003002.2):c.52+1del",
        "genomic": "NG_012337.1:g.5114del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.*824del",
        "normalized": "NG_012337.1(NM_003002.2):c.*824del",
        "genomic": "NG_012337.1:g.13948del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.*824+10del",
        "normalized": "NG_012337.1(NM_003002.2):c.*834del",
        "genomic": "NG_012337.1:g.13958del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.4:c.1del",
        "input_spdi": ["NM_003002.4:35:1:", "NM_003002.4:35:A:"],
        "normalized": "NM_003002.4:c.1del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1(NM_004321.7):c.101del",
        "normalized": "NG_029724.1(NM_004321.7):c.102del",
        "genomic": "NG_029724.1:g.27557del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1(NM_004321.7):c.101del",
        "normalized": "",
        "genomic": "NG_029724.1:g.27557del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1:g.10_20del",
        "normalized": "NG_029724.1:g.10_20del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1:g.10_20del11",
        "normalized": "NG_029724.1:g.10_20del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1:g.10delG",
        "normalized": "NG_029724.1:g.10del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_029724.1:g.10_11delGT",
        "normalized": "NG_029724.1:g.10_11del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_022124.6):c.3306del",
        "normalized": "NG_008835.1(NM_022124.6):c.3306del",
        "normalized_alt": "NG_008835.1(NM_022124.6):c.3304_3306T[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_022124.6):c.3304del",
        "normalized": "NG_008835.1(NM_022124.6):c.3306del",
        "normalized_alt": "NG_008835.1(NM_022124.6):c.3304_3306T[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_022124.6):c.3304_3305del",
        "normalized": "NG_008835.1(NM_022124.6):c.3305_3306del",
        "normalized_alt": "NG_008835.1(NM_022124.6):c.3304_3306T[1]",
        "genomic": "NG_008835.1:g.320803_320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_001168390.2):c.*3188del",
        "normalized": "NG_008835.1(NM_001168390.2):c.*3188del",
        "normalized_alt": "NG_008835.1(NM_001168390.2):c.*3186_*3188A[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_001168390.2):c.*3187del",
        "normalized": "NG_008835.1(NM_001168390.2):c.*3188del",
        "normalized_alt": "NG_008835.1(NM_001168390.2):c.*3186_*3188A[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_001168390.2):c.*3186del",
        "normalized": "NG_008835.1(NM_001168390.2):c.*3188del",
        "normalized_alt": "NG_008835.1(NM_001168390.2):c.*3186_*3188A[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(NM_001168390.2):c.*3186_*3187del",
        "normalized": "NG_008835.1(NM_001168390.2):c.*3187_*3188del",
        "normalized_alt": "NG_008835.1(NM_001168390.2):c.*3186_*3188A[1]",
        "genomic": "NG_008835.1:g.320803_320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1:g.320801del",
        "normalized": "NG_008835.1:g.320801del",
        "normalized_alt": "NG_008835.1:g.320801del",
        "genomic": "NG_008835.1:g.320801del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1:g.320802del",
        "normalized": "NG_008835.1:g.320804del",
        "normalized_alt": "NG_008835.1:g.320802_320804T[2]",
        "genomic": "NG_008835.1:g.320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1:g.320801_320802del",
        "normalized": "NG_008835.1:g.320801_320802del",
        "normalized_alt": "NG_008835.1:g.320801_320802del",
        "genomic": "NG_008835.1:g.320801_320802del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1:g.320802_320803del",
        "normalized": "NG_008835.1:g.320803_320804del",
        "normalized_alt": "NG_008835.1:g.320802_320804T[1]",
        "genomic": "NG_008835.1:g.320803_320804del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_008835.1(CDH23_v001):c.1449+846delA",
        "normalized": "NG_008835.1(NM_022124.6):c.1449+858del",
        "normalized_alt": "NG_008835.1(NM_022124.6):c.1449+846_1449+858A[12]",
        "genomic": "NG_008835.1:g.255529del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_009113.2(NM_014249.4):c.948delC",
        "normalized": "NG_009113.2(NM_014249.4):c.951del",
        "normalized_alt": "NG_009113.2(NM_014249.4):c.948_951C[3]",
        "genomic": "NG_009113.2:g.8038del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_007107.2(NM_004992.3):c.378-17delT",
        "normalized": "NG_007107.2(NM_004992.3):c.378-17del",
        "normalized_alt": "NG_007107.2(NM_004992.3):c.378-19_378-17T[2]",
        "genomic": "NG_007107.2:g.110661del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_009113.2(NR2E3_v002):c.948delC",
        "normalized": "",
        "genomic": "NG_009113.2:g.8038del",
        "to_test": False,
    },
    {
        "keywords": [],
        "input": "NG_009113.2(NM_016346.4):c.948delC",
        "normalized": "NG_009113.2(NM_016346.4):c.951del",
        "normalized_alt": "NG_009113.2(NM_016346.4):c.948_951C[3]",
        "genomic": "NG_009113.2:g.8038del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_009497.1(NM_206933.2):c.8682-19dupT",
        "normalized": "NG_009497.1(NM_206933.2):c.8682-19dup",
        "normalized_alt": "NG_009497.1(NM_206933.2):c.8682-25_8682-19T[8]",
        "genomic": "NG_009497.1:g.561208dup",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_009497.1(USH2A_v001):c.8682-19dup",
        "normalized": "NG_009497.1(NM_206933.2):c.8682-19dup",
        "normalized_alt": "NG_009497.1(NM_206933.2):c.8682-25_8682-19T[8]",
        "genomic": "NG_009497.1:g.561208dup",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_007485.1(NM_058195.3):c.141_142del",
        "normalized": "NG_007485.1(NM_058195.3):c.141_142del",
        "normalized_alt": "NG_007485.1(NM_058195.3):c.141_142del",
        "genomic": "NG_007485.1:g.5301_5302del",
        "coding_protein_descriptions": {
            (
                "NG_007485.1(NM_000077.4):c.-19364_-19363del",
                "NG_007485.1(NP_000068.1):p.(=)",
            ),
        },
        "noncoding": ["NG_007485.1(NR_024274.1):n.616+26436_616+26437del"],
        "protein_description": "NG_007485.1(NP_478102.2):p.(Met48AlafsTer14)",
        "rna_description": "NG_007485.1(NM_058195.3):r.(141_142del)",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.169T>A",
        "normalized": "NG_012337.1(NM_003002.2):c.169T>A",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.169T>A",
        "genomic": "NG_012337.1:g.6127T>A",
        "protein_description": "NG_012337.1(NP_002993.1):p.(Ser57Thr)",
        "rna_description": "NG_012337.1(NM_003002.2):r.(169u>a)",
        "rna_description_alt": False,
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.6932_6933insAGCAACGTGATCGCCTCCCTCACCT",
        "normalized": "LRG_303:g.6908_6932dup",
        "normalized_alt": "LRG_303:g.6908_6932dup",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.6932_6933insAGCAACGTGATCGCCTCCCTCACCT[0]",
        "normalized": "LRG_303:g.=",
        "normalized_alt": "LRG_303:g.=",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.6932_6933insAGCAACGTGATCGCCTCCCTCACCT[1]",
        "normalized": "LRG_303:g.6908_6932dup",
        "normalized_alt": "LRG_303:g.6908_6932dup",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.6932_6933insAGCAACGTGATCGCCTCCCTCACCT[2]",
        "normalized": "LRG_303:g.6908_6932AGCAACGTGATCGCCTCCCTCACCT[3]",
        "normalized_alt": "LRG_303:g.6908_6932AGCAACGTGATCGCCTCCCTCACCT[3]",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.6908_6932AGCAACGTGATCGCCTCCCTCACCT[0]",
        "normalized": "LRG_303:g.6908_6932del",
        "normalized_alt": "LRG_303:g.6908_6932del",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.4_5insGT[5]",
        "normalized": "LRG_303:g.1_4GT[7]",
        "normalized_alt": "LRG_303:g.1_4GT[7]",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.3_4GT[5]",
        "normalized": "LRG_303:g.1_4GT[6]",
        "normalized_alt": "LRG_303:g.1_4GT[6]",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.1_2GT[0]",
        "normalized": "LRG_303:g.3_4del",
        "normalized_alt": "LRG_303:g.1_4GT[1]",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.3_4GT[0]",
        "normalized": "LRG_303:g.3_4del",
        "normalized_alt": "LRG_303:g.1_4GT[1]",
        "to_test": True,
    },
    {
        "keywords": ["repeat"],
        "input": "LRG_303:g.3_4GT[2]",
        "normalized": "LRG_303:g.3_4dup",
        "normalized_alt": "LRG_303:g.1_4GT[3]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "reverse_strand"],
        "input": "NG_009299.1(NM_017668.3):c.*16_*18T[8]",
        "normalized": "NG_009299.1(NM_017668.3):c.*16_*19T[9]",
        "normalized_alt": "NG_009299.1(NM_017668.3):c.*16_*19T[9]",
        "genomic": "NG_009299.1:g.137761_137764A[9]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "reverse_strand"],
        "input": "NG_009299.1(NM_017668.3):c.33_35CAA[5]",
        "normalized_alt": "NG_009299.1(NM_017668.3):c.34_39AAC[6]",
        "genomic": "NG_009299.1:g.137803_137808TTG[6]",
        "to_test": True,
    },
    {
        "keywords": ["issue #25"],
        "input": "NG_012337.1:g.[7109T>A;7110del]",
        "normalized_alt": "NG_012337.1:g.7109_7110delinsA",
        "genomic": "NG_012337.1:g.7109_7110delinsA",
        "to_test": True,
    },
    {
        "keywords": ["issue #10"],
        "input": "NG_012337.1(SDHD_v001):c.274G>T",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.274G>T",
        "genomic": "NG_012337.1:g.7125G>T",
        "to_test": True,
    },
    {
        "keywords": ["issue #10"],
        "input": "NG_012337.1(SDHD):c.274G>T",
        "normalized": "NG_012337.1(NM_003002.2):c.274G>T",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.274G>T",
        "genomic": "NG_012337.1:g.7125G>T",
        "to_test": True,
    },
    {
        "keywords": ["issue #10"],
        "input": "NG_012337.1(10683):c.274G>T",
        "normalized": "NG_012337.1(NM_003002.2):c.274G>T",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.274G>T",
        "genomic": "NG_012337.1:g.7125G>T",
        "to_test": True,
    },
    {
        "keywords": ["reverse strand sequence"],
        "input": "NG_009299.1(NM_017668.3):c.41A>C",
        "normalized": "NG_009299.1(NM_017668.3):c.41A>C",
        "normalized_alt": "NG_009299.1(NM_017668.3):c.41A>C",
        "genomic": "NG_009299.1:g.137800T>G",
        "coding_protein_descriptions": {
            (
                "NG_009299.1(NM_001040113.2):c.4316T>G",
                "NG_009299.1(NP_001035202.1):p.(Leu1439Arg)",
            ),
            (
                "NG_009299.1(NM_002474.3):c.4295T>G",
                "NG_009299.1(NP_002465.1):p.(Leu1432Arg)",
            ),
            (
                "NG_009299.1(NM_001143979.2):c.41A>C",
                "NG_009299.1(NP_001137451.1):p.(Gln14ProfsTer68)",
            ),
        },
        "protein_description": "NG_009299.1(NP_060138.1):p.(Gln14ProfsTer68)",
        "rna_description": "NG_009299.1(NM_017668.3):r.(41a>c)",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.7125G>T",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_003002.2):c.274G>T",
                "NG_012337.1(NP_002993.1):p.(Asp92Tyr)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24:g.5526_5533del",
        "coding_protein_descriptions": {
            (
                "LRG_24t1:c.127_134del",
                "LRG_24p1:p.(Gly43ArgfsTer65)",
            ),
            (
                "LRG_24t2:c.127_134del",
                "LRG_24p2:p.(Gly43ArgfsTer65)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_012459.2):c.5_6delinsTAG",
        "normalized": "NG_012337.1(NM_012459.2):c.5_6delinsTAG",
        "genomic": "NG_012337.1:g.4917_4918delinsCTA",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Arg2LeufsTer23)",
        "rna_description": "NG_012337.1(NM_012459.2):r.(5_6delinsuag)",
        "rna_description_alt": "NG_012337.1(NM_012459.2):r.([4_5insua;6del])",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_012459.2):c.4_6delinsGTA",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Arg2Val)",
        "rna_description": "NG_012337.1(NM_012459.2):r.(4_6delinsgua)",
        "rna_description_alt": "NG_012337.1(NM_012459.2):r.([4del;6delinsua])",
        "to_test": True,
    },
    {
        "keywords": ["reference", "LRG", "replace"],
        "input": "LRG_303t1:c.10_11insLRG_1t1:c.100_101",
        "normalized": "LRG_303t1:c.10_11insGA",
        "infos": ["ICORRECTEDLRGREFERENCE", "ILRGWARNING", "ICORRECTEDLRGREFERENCE", "ILRGWARNING"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_303:g.[105_106del;6681G>C;6883_6884insTTTCGCCCCTTTCGCCCC]",
        "normalized": "LRG_303:g.[108_109del;6681G>C;6875_6883TTTCGCCCC[3]]",
        "normalized_alt": "LRG_303:g.[106_109AC[1];6681G>C;6875_6883TTTCGCCCC[3]]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.13124_13125del",
        "input_spdi": ["NG_012337.1:13123:2:", "NG_012337.1:13123:AC:"],
        "normalized": "NG_012337.1:g.13124_13125del",
        "normalized_alt": "NG_012337.1:g.13124_13125del",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_003002.2):c.480_*1del",
                "NG_012337.1(NP_002993.1):p.(Ter160CysextTer29)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.[10del;23_25del;36_37insAAT]",
        "normalized": "NG_012337.1(NM_012459.2):c.[10del;23_25del;37_38insATA]",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.[10del;23_25del;37_38insATA]",
        "genomic": "NG_012337.1:g.[4886_4887insATT;4898_4900del;4913del]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.7125G>TA",
        "normalized": "NG_012337.1:g.7125delinsTA",
        "normalized_alt": "NG_012337.1:g.7125delinsTA",
        "infos": ["ICORRECTEDVARIANTTYPE"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[274G>T;278A>G]",
        "normalized": "NG_012337.1(NM_003002.2):c.[274G>T;278A>G]",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.[274G>T;278A>G]",
        "genomic": "NG_012337.1:g.[7125G>T;7129A>G]",
        "protein_description": "NG_012337.1(NP_002993.1):p.(Asp92_Tyr93delinsTyrCys)",
        "rna_description": "NG_012337.1(NM_003002.2):r.([274g>u;278a>g])",
        "to_test": True,
    },
    {
        "keywords": ["no operation"],
        "input": "NG_012337.1:274",
        "normalized": "NG_012337.1:g.274",
        "normalized_alt": "NG_012337.1:g.274",
        "to_test": True,
    },
    {
        "keywords": ["no operation"],
        "input": "NG_012337.1(NM_003002.2):c.[274;600]",
        "normalized": "NG_012337.1(NM_003002.2):c.[274;*120]",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.[274;*120]",
        "genomic": "NG_012337.1:g.[7125;13244]",
        "to_test": True,
    },
    {
        "keywords": ["protein reverse strand end of CDS"],
        "input": "NG_012337.1(NM_012459.2):c.297_*1del",
        "normalized": "NG_012337.1(NM_012459.2):c.297_*1del",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.297_*1del",
        "genomic": "NG_012337.1:g.3448_3449del",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ter99TyrextTer6)",
        "rna_description": "NG_012337.1(NM_012459.2):r.(297_*1del)",
        "to_test": True,
    },
    {
        "keywords": ["protein reverse strand end of CDS"],
        "input": "NG_012337.1(NM_012459.2):c.-35_*1del",
        "normalized": "NG_012337.1(NM_012459.2):c.-35_*1del",
        # "normalized_alt": "NG_012337.1(NM_012459.2):c.-35_*1del",
        "genomic": "NG_012337.1:g.3448_4957del",
        "to_test": True,
    },
    {
        "keywords": ["protein reverse strand end of CDS"],
        "input": "NG_012337.1(NM_012459.2):c.-1_*1del",
        "normalized": "NG_012337.1(NM_012459.2):c.1_*2del",
        # "normalized_alt": "NG_012337.1(NM_012459.2):c.1_*2del",
        "genomic": "NG_012337.1:g.3449_4924del",
        "protein_description": "NG_012337.1(NP_036591.2):p.?",
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_009299.1(NM_017668.3):c.[41A>C;250del]",
        "normalized": "NG_009299.1(NM_017668.3):c.[41A>C;*189del]",
        "normalized_alt": "NG_009299.1(NM_017668.3):c.[41A>C;*189del]",
        "genomic": "NG_009299.1:g.[137591del;137800T>G]",
        "coding_protein_descriptions": {
            (
                "NG_009299.1(NM_001040113.2):c.[4138-31del;4316T>G]",
                "NG_009299.1(NP_001035202.1):p.(Leu1439Arg)",
                # TODO: Check if it should be '?'
            ),
            (
                "NG_009299.1(NM_002474.3):c.[4117-31del;4295T>G]",
                "NG_009299.1(NP_002465.1):p.(Leu1432Arg)",
                # TODO: Check if it should be '?'
            ),
            (
                "NG_009299.1(NM_001143979.2):c.[41A>C;*189del]",
                "NG_009299.1(NP_001137451.1):p.?",
                # TODO: Check if it should not be '?'
            ),
        },
        "protein_description": "NG_009299.1(NP_060138.1):p.?",
        # TODO: Check if it should not be '?'
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_009299.1(NM_017668.3):c.[250del;41A>C]",
        "normalized": "NG_009299.1(NM_017668.3):c.[41A>C;*189del]",
        "normalized_alt": "NG_009299.1(NM_017668.3):c.[41A>C;*189del]",
        "infos": ["ICORRECTEDPOINT", "ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_009299.1(NM_017668.3):c.[41>CA;250del]",
        "normalized": "NG_009299.1(NM_017668.3):c.[40dup;*189del]",
        "genomic": "NG_009299.1:g.[137591del;137802dup]",
        "infos": ["ICORRECTEDVARIANTTYPE", "ICORRECTEDPOINT"],
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_009299.1(NM_017668.3):c.[250del;41>CA]",
        "normalized": "NG_009299.1(NM_017668.3):c.[40dup;*189del]",
        "infos": ["ICORRECTEDVARIANTTYPE", "ICORRECTEDPOINT", "ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_009299.1(NM_002474.3):c.[310del;295G>A]",
        "normalized": "NG_009299.1(NM_002474.3):c.[295G>A;311del]",
        "normalized_alt": "NG_009299.1(NM_002474.3):c.[295G>A;310_311A[1]]",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.400_401insNM_003002.4:100_102",
        "normalized": "NG_012337.1(NM_003002.2):c.399_401T[6]",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.399_401T[6]",
        "infos": ["ICORRECTEDCOORDINATESYSTEM"],
        "to_test": True,
    },
    {
        "keywords": ["there should be no deleted sequence mismatch error"],
        "input": "NG_012337.1(NM_003002.2):c.2740000T>T",
        "infos": ["ICORRECTEDPOINT"],
        "errors": ["EOUTOFBOUNDARY"],
        "to_test": True,
    },
    {
        "keywords": ["no operation (equal)"],
        "input": "NM_002001.2:c.=",
        "normalized": "NM_002001.2:c.=",
        "normalized_alt": "NM_002001.2:c.=",
        "infos": ["IWHOLETRANSCRIPTEXON", "IMRNAGENOMICTIP"],
        "to_test": True,
    },
    {
        "keywords": ["no operation with selector (equal)"],
        "input": "NG_012337.1(NM_003002.2):c.=",
        "normalized": "NG_012337.1(NM_003002.2):c.=",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.=",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.274+20C>T",
        "errors": ["EINTRONIC"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.[100del;274+20C>T]",
        "errors": ["EINTRONIC"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.[274+20C>T;300del]",
        "errors": ["EINTRONIC"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.[100del;200_201insNM_003002.2:274+20]",
        "infos": [
            "ICORRECTEDCOORDINATESYSTEM",
            "IWHOLETRANSCRIPTEXON",
            "IWHOLETRANSCRIPTEXON",
        ],
        "errors": ["EINTRONIC"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NR_038420.1:n.100+10del",
        "errors": ["EINTRONIC"],
        "to_test": True,
    },
    {
        "keywords": ["ensembl", "plus strand"],
        "input": "ENST00000375549:c.100del",
        "normalized": "ENST00000375549.8:c.102del",
        "normalized_alt": "ENST00000375549.8:c.100_102T[2]",
        "to_test": True,
    },
    {
        "keywords": ["ensembl", "plus strand"],
        "input": "ENST00000375549.8:c.100del",
        "normalized": "ENST00000375549.8:c.102del",
        "normalized_alt": "ENST00000375549.8:c.100_102T[2]",
        "to_test": True,
    },
    {
        "keywords": ["ensembl", "plus strand"],
        "input": "ENSG00000204370.13(ENST00000375549.8):c.100del",
        "normalized": "ENSG00000204370.13(ENST00000375549.8):c.102del",
        "normalized_alt": "ENSG00000204370.13(ENST00000375549.8):c.100_102T[2]",
        "to_test": True,
    },
    {
        "keywords": ["ensembl"],
        "input": "ENST00000375549.7:c.100del",
        "errors": ["ERETR"],
        "to_test": True,
    },
    {
        "keywords": ["ensembl", "minus strand"],
        "input": "ENST00000452863.10:c.9del",
        "normalized": "ENST00000452863.10:c.10del",
        "normalized_alt": "ENST00000452863.10:c.9_10C[1]",
        "to_test": True,
    },
    {
        "keywords": ["ensembl", "minus strand"],
        "input": "ENSG00000184937.16(ENST00000452863.10):c.9del",
        "normalized": "ENSG00000184937.16(ENST00000452863.10):c.10del",
        "normalized_alt": "ENSG00000184937.16(ENST00000452863.10):c.9_10C[1]",
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[104_105insA;105del;105_106insC]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[104_105insA;105_106insC;105del]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[105del;104_105insA;105_106insC]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[105del;105_106insC;104_105insA]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[105_106insC;104_105insA;105del]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#46"],
        "input": "NG_012337.1:g.[105_106insC;105del;104_105insA]",
        "normalized": "NG_012337.1:g.105delinsAC",
        "normalized_alt": "NG_012337.1:g.105delinsAC",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#46", "reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.[7_8insC;8del]",
        "normalized": "NG_012337.1(NM_012459.2):c.8A>C",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.8A>C",
        "to_test": True,
    },
    {
        "keywords": ["#46", "reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.[8del;7_8insC]",
        "normalized": "NG_012337.1(NM_012459.2):c.8A>C",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.8A>C",
        "infos": ["ISORTEDVARIANTS"],
        "to_test": True,
    },
    {
        "keywords": ["#49", "mitochondrion"],
        "input": "NC_012920.1:g.3243A>G",
        "input_spdi": ["NC_012920.1:3242:A:G", "NC_012920.1:3242:1:G"],
        "normalized": "NC_012920.1:m.3243A>G",
        "normalized_alt": "NC_012920.1:m.3243A>G",
        "infos": ["ICORRECTEDCOORDINATESYSTEM"],
        "to_test": True,
    },
    {
        "keywords": ["#49", "mitochondrion"],
        "input": "NC_012920.1:m.3243A>G",
        "normalized": "NC_012920.1:m.3243A>G",
        "normalized_alt": "NC_012920.1:m.3243A>G",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.[4_5insT;4insA;4_5insA]",
        "errors": ["EINSERTIONRANGE", "EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.[4_5insT;4_5insA]",
        "errors": ["EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.[4del;4_5insT;4insA;4_5insA]",
        "errors": ["EINSERTIONRANGE", "EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.[4_5insT;4insA;4_5insA;5del]",
        "errors": ["EINSERTIONRANGE", "EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.[4del;4_5insT;4insA;4_5insA;5del]",
        "errors": ["EINSERTIONRANGE", "EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[273_274insT;274G>T;274_275insA]",
        "normalized": "NG_012337.1(NM_003002.2):c.274delinsTTA",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.274delinsTTA",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[274_275delinsT;274_275insA]",
        "errors": ["EOVERLAP"],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[273_274insT;274G>T;274_275insA]",
        "normalized": "NG_012337.1(NM_003002.2):c.274delinsTTA",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.274delinsTTA",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.pterdel",
        "normalized": "NG_012337.1(NM_003002.2):c.-5059del",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.-5061_-5059G[2]",
        "genomic": "NG_012337.1:g.3del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1:g.pterdel",
        "normalized": "NG_012337.1:g.3del",
        "normalized_alt": "NG_012337.1:g.1_3G[2]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.qterdel",
        "normalized": "NG_012337.1(NM_003002.2):c.*2824del",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.*2824del",
        "genomic": "NG_012337.1:g.15948del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.pterdel",
        "normalized": "NM_003002.2:c.-61del",
        "normalized_alt": "NM_003002.2:c.-61del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NM_003002.2:c.qterdel",
        "normalized": "NM_003002.2:c.*841del",
        "normalized_alt": "NM_003002.2:c.*824_*841A[17]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24:g.5525_5532delinsNM_003002.2:c.pter_-51",
        "normalized": "LRG_24:g.5525_5532delinsGTGGGAATTGT",
        "normalized_alt": "LRG_24:g.[5523_5525C[2];5526_5527insT;5530_5532delinsAATTGT]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24:g.5525_5532delinsNM_003002.2:c.*835_qter",
        "input_spdi": ["LRG_24:5524:8:AAAAAAA", "LRG_24:5524:CGGGGCAC:AAAAAAA"],
        "normalized": "LRG_24:g.5525_5532delinsAAAAAAA",
        "normalized_alt": "LRG_24:g.5525_5532delinsA[7]",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24t1:c.126_133delins[NM_003002.2:c.pter_-51;NM_003002.2:c.*835_qter]",
        "normalized": "LRG_24t1:c.126_133delinsGTGGGAATTGTAAAAAAA",
        "normalized_alt": "LRG_24t1:c.126_133delinsGTGGGAATTGTAAAAAAA",
        "genomic": "LRG_24:g.5525_5532delinsGTGGGAATTGTAAAAAAA",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24t1:c.pter_qterdelinspter_qter",
        "normalized": "LRG_24t1:c.=",
        "normalized_alt": "LRG_24t1:c.=",
        "genomic": "LRG_24:g.=",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "LRG_24t1:c.pter_qterdelins[pter_qter;NM_003002.2:c.*835_qter]",
        "normalized": "LRG_24t1:c.*2327_*2328insAAAAAAA",
        "normalized_alt": "LRG_24t1:c.*2327_*2328insA[7]",
        "genomic": "LRG_24:g.11486_11487insAAAAAAA",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[274=;275del]",
        "normalized": "NG_012337.1(NM_003002.2):c.275del",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.275del",
        "genomic": "NG_012337.1:g.7126del",
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.1(NM_003002.2):c.[274del;275=]",
        "normalized": "NG_012337.1(NM_003002.2):c.274del",
        "normalized_alt": "NG_012337.1(NM_003002.2):c.273_274G[1]",
        "genomic": "NG_012337.1:g.7125del",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "dbsnp"],
        "input": "NG_012337.1:g.4917GC[5]",
        "input_spdi": ["NG_012337.1:4916:4:GCGCGCGCGC", "NG_012337.1:4916:GCGC:GCGCGCGCGC"],
        "genomic": "NG_012337.1:g.4917_4920GC[5]",
        "normalized": "NG_012337.1:g.4917_4920GC[5]",
        "normalized_alt": "NG_012337.1:g.4917_4920GC[5]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "dbsnp", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.3GC[5]",
        "normalized": "NG_012337.1(NM_012459.2):c.3_6GC[5]",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.3_6GC[5]",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Arg2_Lys3insAlaArg)",
        "genomic": "NG_012337.1:g.4917_4920GC[5]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "dbsnp"],
        "input": "NG_012337.1:g.4911GT[5]",
        "input_spdi": ["NG_012337.1:4910:4:GTGTGTGTGT", "NG_012337.1:4910:GTGT:GTGTGTGTGT"],
        "genomic": "NG_012337.1:g.4911_4914GT[5]",
        "normalized": "NG_012337.1:g.4911_4914GT[5]",
        "normalized_alt": "NG_012337.1:g.4911_4914GT[5]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "dbsnp", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.10CA[5]",
        "normalized": "NG_012337.1(NM_012459.2):c.10_13CA[5]",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.10_13CA[5]",
        "genomic": "NG_012337.1:g.4911_4914GT[5]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.6delinsCCCC",
        "normalized": "NG_012337.1(NM_012459.2):c.6C[4]",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.6C[4]",
        "genomic": "NG_012337.1:g.4917G[4]",
        "to_test": True,
    },
    {
        "keywords": ["repeat", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.6C[4]",
        "normalized": "NG_012337.1(NM_012459.2):c.6C[4]",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.6C[4]",
        "genomic": "NG_012337.1:g.4917G[4]",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Arg2_Lys3insPro)",
        "to_test": True,
    },
    {
        "keywords": ["duplication", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.5_6dup",
        "normalized": "NG_012337.1(NM_012459.2):c.5_6dup",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.3_6GC[3]",
        "genomic": "NG_012337.1:g.4919_4920dup",
        "to_test": True,
    },
    {
        "keywords": ["duplication", "reverse"],
        "input": "NG_012337.1(NM_012459.2):c.5dup",
        "normalized": "NG_012337.1(NM_012459.2):c.5dup",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.5dup",
        "genomic": "NG_012337.1:g.4918dup",
        "to_test": True,
    },
    {
        "keywords": ["superfluous location should be within sequence (#69)"],
        "input": "NM_003002.4:c.[-100A>C;20000A>C]",
        "errors": [
            "EOUTOFBOUNDARY",
            "EOUTOFBOUNDARY",
        ],
        "to_test": True,
    },
    {
        "keywords": ["protein reverse strand exon end"],
        "input": "NG_008835.1(NM_022153.2):c.568del",
        "normalized": "NG_008835.1(NM_022153.2):c.568del",
        "normalized_alt": "NG_008835.1(NM_022153.2):c.566_568A[2]",
        "genomic": "NG_008835.1:g.368924del",
        "coding_protein_descriptions": {
            (
                "NG_008835.1(NM_022124.6):c.4846-16810del",
                "NG_008835.1(NP_071407.4):p.(=)",
            ),
        },
        "protein_description": "NG_008835.1(NP_071436.1):p.(Asn190ThrfsTer14)",
        "rna_description": "NG_008835.1(NM_022153.2):r.(569del)",
        "rna_description_alt": False,
        "to_test": True,
    },
    {
        "keywords": ["protein reverse strand exon end splice site error"],
        "input": "NG_008835.1(NM_022153.2):c.82del",
        "normalized": "NG_008835.1(NM_022153.2):c.82+1del",
        "normalized_alt": "NG_008835.1(NM_022153.2):c.82_82+1G[1]",
        "genomic": "NG_008835.1:g.381412del",
        "coding_protein_descriptions": {
            (
                "NG_008835.1(NM_022124.6):c.4846-4322del",
                "NG_008835.1(NP_071407.4):p.(=)",
            ),
        },
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse strand",
        ],
        "input": "NG_012337.1(NM_012459.2):c.15_17dup",
        "normalized": "NG_012337.1(NM_012459.2):c.15_17dup",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.15_17dup",
        "genomic": "NG_012337.1:g.4907_4909dup",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*3781_*3783dup",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*3781_*3783dup",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3781_*3783dup",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Cys6dup)",
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse strand",
        ],
        "input": "NG_012337.1(NM_012459.2):c.15_16insTGGAAGGTGGCGAGCCT",
        "normalized": "NG_012337.1(NM_012459.2):c.17_18insGAAGGTGGCGAGCCTTG",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.17_18insGAAGGTGGCGAGCCTTG",
        "genomic": "NG_012337.1:g.4907_4908ins[4888_4903;A]",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*3781_*3782ins[*3762_*3777;A]",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*3781_*3782ins[*3762_*3777;A]",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3781_*3782ins[*3762_*3777;A]",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Cys6TrpfsTer13)",
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse strand exon end",
        ],
        "input": "NG_012337.1(NM_012459.2):c.129G>T",
        "normalized": "NG_012337.1(NM_012459.2):c.129G>T",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.129G>T",
        "genomic": "NG_012337.1:g.4794C>A",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*3668C>A",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*3668C>A",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*3668C>A",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Gln43His)",
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse strand exon end",
        ],
        "input": "NG_012337.1(NM_012459.2):c.130G>A",
        "normalized": "NG_012337.1(NM_012459.2):c.130G>A",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.130G>A",
        "genomic": "NG_012337.1:g.3616C>T",
        "coding_protein_descriptions": {
            (
                "NG_012337.1(NM_018195.3):c.*2490C>T",
                "NG_012337.1(NP_060665.3):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082969.1):c.*2490C>T",
                "NG_012337.1(NP_001076438.1):p.(=)",
            ),
            (
                "NG_012337.1(NM_001082970.1):c.*2490C>T",
                "NG_012337.1(NP_001076439.1):p.(=)",
            ),
        },
        "protein_description": "NG_012337.1(NP_036591.2):p.(Val44Met)",
        "to_test": True,
    },
    {
        "keywords": [
            "exon boundary insertion on mRNA sequence (no introns)",
        ],
        "input": "NM_003002.4:c.169_170insATA",
        "normalized": "NM_003002.4:c.169_170insATA",
        "normalized_alt": "NM_003002.4:c.169_170insATA",
        "rna_description": "NM_003002.4:r.(169_170insaua)",
        "protein_description": "NM_003002.4(NP_002993.1):p.(Ser57delinsTyrThr)",

        "to_test": True,
    },
    {
        "keywords": ["no cds for coding transcripts #73"],
        "input": "NG_009930.1(NM_001099625.2):c.1010",
        "errors": [
            "ENOCDS",
        ],
        "to_test": True,
    },
    {
        "keywords": ["no cds for coding transcripts #73", "intronic offset"],
        "input": "NG_009930.1(NM_001099625.2):c.1010+1del",
        "errors": [
            "ENOCDS",
        ],
        "to_test": True,
    },
    {
        "keywords": ["no cds for coding transcripts #73"],
        "input": "NG_012337.3(NM_003002.4):c.274delinsNG_009930.1(NM_001099625.2):c.1010",
        "errors": [
            "ENOCDS",
        ],
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse strand whole exon deletion with shift"
        ],
        "input": "NG_008835.1(NM_022153.2):c.677-21_704+62del",
        "normalized": "NG_008835.1(NM_022153.2):c.677-18_704+65del",
        "normalized_alt": "NG_008835.1(NM_022153.2):c.677-18_704+65del",
        "rna_description": "NG_008835.1(NM_022153.2):r.(677_704del)",
        "rna_description_alt": False,
        "protein_description": "NG_008835.1(NP_071436.1):p.(Arg226ProfsTer102)",
        "to_test": True,
    },
    {
        "keywords": [
            "protein reverse whole exon deletion no shift"
        ],
        "input": "NG_008835.1(NM_022153.2):c.677-20_704+62del",
        "normalized": "NG_008835.1(NM_022153.2):c.677-20_704+62del",
        "normalized_alt": "NG_008835.1(NM_022153.2):c.677-20_704+62del",
        "rna_description": "NG_008835.1(NM_022153.2):r.(677_704del)",
        "rna_description_alt": False,
        "protein_description": "NG_008835.1(NP_071436.1):p.(Arg226ProfsTer102)",
        "to_test": True,
    },
    {
        "keywords": [
            "delins inversion"
        ],
        "input": "NM_003002.4:c.206_210delins190_220inv",
        "normalized": "NM_003002.4:c.206_209delins191_220inv",
        "normalized_alt": "NM_003002.4:c.[205_206insCACTGACAACCCTCTCGCT;207_208insTCC;209_210insTGGA]",
        "rna_description": "NM_003002.4:r.(206_209delinscacugacaacccucucgcuaguccagugga)",
        "rna_description_alt": "NM_003002.4:r.([205_206inscacugacaacccucucgcu;207_208insucc;209_210insugga])",
        "protein_description": "NM_003002.4(NP_002993.1):p.(Glu69AlafsTer26)",
        "to_test": True,
    },
    {
        "keywords": [
            "insertion with positions other reference reverse strand"
        ],
        "input": "NG_012337.3:g.136delinsNG_012337.1(NM_012459.2):c.200",
        "normalized": "NG_012337.3:g.136A>C",
        "normalized_alt": "NG_012337.3:g.136A>C",
        "to_test": True,
    },
    {
        "keywords": [
            "insertion with positions other reference reverse strand"
        ],
        "input": "NG_012337.3(NM_003002.4):c.274delinsNG_012337.1(NM_012459.2):c.200_203",
        "normalized": "NG_012337.3(NM_003002.4):c.274delinsCTGA",
        "normalized_alt": "NG_012337.3(NM_003002.4):c.[273_274insCT;275dup]",
        "rna_description": "NG_012337.3(NM_003002.4):r.(274delinscuga)",
        "rna_description_alt": "NG_012337.3(NM_003002.4):r.([273_274inscu;275dup])",
        "protein_description": "NG_012337.3(NP_002993.1):p.(Asp92delinsLeuAsn)",
        "to_test": True,
    },
    {
        "keywords": [
            "insertion with positions other reference reverse strand"
        ],
        "input": "NG_012337.1(NM_012459.2):c.274delinsNG_012337.3(NM_003002.4):c.200_203",
        "normalized": "NG_012337.1(NM_012459.2):c.274delinsCTAG",
        "normalized_alt": "NG_012337.1(NM_012459.2):c.[273_274insCT;274_275insG]",
        "rna_description": "NG_012337.1(NM_012459.2):r.(274delinscuag)",
        "rna_description_alt": "NG_012337.1(NM_012459.2):r.([273_274inscu;274_275insg])",
        "protein_description": "NG_012337.1(NP_036591.2):p.(Ile92delinsLeuVal)",
        "to_test": True,
    },
    {
        "keywords": ["non coding with coding coordinate system"],
        "input": "NR_038420.1:c.10del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["non coding with genomic system"],
        "input": "NR_038420.1:g.10del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["non coding with mitochondrion system"],
        "input": "NR_038420.1:m.10del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["non coding with coding coordinate system"],
        "input": "NG_007485.1(NR_024274.1):c.616del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["non coding with coding coordinate system"],
        "input": "NM_003002.4:n.206_210del",
        "normalized": "NM_003002.4:c.171_175del",
        "normalized_alt": "NM_003002.4:c.171_175del",
        "rna_description": "NM_003002.4:r.(171_175del)",
        "protein_description": "NM_003002.4(NP_002993.1):p.(Gly58GlnfsTer9)",
        "to_test": True,
    },

    {
        "keywords": ["non coding with genomic coordinate system"],
        "input": "NG_007485.1(NR_024274.1):g.616del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["non coding with mitochondrion coordinate system"],
        "input": "NG_007485.1(NR_024274.1):m.616del",
        "errors": [
            "ECOORDINATESYSTEMMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["coding transcript with non coding coordinate system"],
        "input": "NG_007485.1(NM_058195.3):n.204_205insATC",
        "normalized": "NG_007485.1(NM_058195.3):c.44_45insATC",
        "normalized_alt": "NG_007485.1(NM_058195.3):c.44_45insATC",
        "rna_description": "NG_007485.1(NM_058195.3):r.(44_45insauc)",
        "to_test": True,
    },
    {
        "keywords": ["coding transcript with no cds and non coding coordinate system"],
        "input": "NG_009930.1(NM_001099625.2):n.110del",
        "errors": [
            "ENOCDS",
        ],
        "to_test": True,
    },
    {
        "keywords": ["mixed repeat"],
        "input": "LRG_1t1:52_153CAG[21]CAA[1]CAG[1]CCG[1]CCA[1]CCG[7]CCT[2]",
        "errors": [
            "EREPEATUNSUPPORTED",
        ],
        "to_test": True,
    },
    {
        "keywords": ["strange variant"],
        "input": "LRG_199t1:c.11LRG_199t1:c.11",
        "errors": [
            "EVARIANTNOTSUPPORTED",
        ],
        "to_test": True,
    },
    {
        "keywords": ["strange variant"],
        "input": "LRG_199t1:c.11LRG_199t1:c.11[10]",
        "normalized": "LRG_199t1:c.11_13G[10]",
        "normalized_alt": "LRG_199t1:c.11_13G[10]",
        "to_test": True,
    },
    {
        "keywords": ["strange variant"],
        "input": "LRG_199t1:c.11NG_012337.3(NM_003002.4):c.14[10]",
        "normalized": "LRG_199t1:c.11_13G[10]",
        "normalized_alt": "LRG_199t1:c.11_13G[10]",
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.274delT",
        "errors": [
            "ESEQUENCEMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.274_275TA[5]",
        "errors": [
            "EREPEATMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3(NM_003002.4):c.274_275AA[4]",
        "errors": [
            "EREPEATMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": ["reverse strand"],
        "input": "NG_012337.1(NM_012459.2):c.10CT[5]",
        "errors": [
            "EREPEATMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3(NM_003002.4):c.274AA[4]",
        "errors": [
            "EREPEATMISMATCH",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3(NM_003002):274+400G>T",
        "errors": [
            "ENOSELECTORFOUND",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3:a.274G>T",
        "errors": [
            "ECOORDINATESYSTEMINVALID",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_007485.1(CDKN2A):n.204_205insATC",
        "errors": [
            "ESELECTOROPTIONS",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_007485.1(CDKN2A_v001):n.204_205insATC",
        "errors": [
            "ESELECTOROPTIONS",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_007485.1(1787):n.204_205insATC",
        "errors": [
            "ESELECTOROPTIONS",
        ],
        "to_test": True,
    },
    {
        "keywords": ["input not for test_description_to_model_to_description"],
        "input": "NG_012337.3(NM_003002.4):c.274G>NG_012337.3(NM_003002.4):c.274G>T",
        "errors": [
            "ESYNTAXNESTED",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3(NM_003002.4):r.274+10G>T",
        "errors": [
            "EINTRONICRNA",
        ],
        "to_test": True,
    },
    {
        "keywords": [],
        "input": "NG_012337.3(NM_003002.4):p.(Asp92Tyr)",
        "normalized": "NG_012337.3(NP_002993.1):p.(Asp92Tyr)",
        "infos": ["ICORRECTEDSELECTORID"],
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "codon", "translation table"],
        # Issue #118: ENST00000361899.2 (MT-ATP6) must be translated with
        # the vertebrate mitochondrial codon table 2, not 1.
        "input": "ENST00000361899.2:c.40A>G",
        "normalized": "ENST00000361899.2:c.40A>G",
        "rna_description": "ENST00000361899.2:r.(40a>g)",
        "protein_description": "ENST00000361899.2(ENSP00000354632):p.(Ile14Val)",
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "gene as selector", "forward strand"],
        # #120: ND4L (gene->CDS, no mRNA) is its own c.selector,
        # distinct from its CDS/protein id YP_003024034.1.
        "input": "NC_012920.1(ND4L):c.10del",
        "normalized": "NC_012920.1(ND4L):c.10del",
        "rna_description": "NC_012920.1(ND4L):r.(10del)",
        "protein_description": "NC_012920.1(YP_003024034.1):p.(Ile4PhefsTer3)",
        "equivalent_descriptions": {
            "m": [{"description": "NC_012920.1:m.10479del"}],
            "n": [
                {"description": "NC_012920.1(TRNR):n.65+10del"},
                {"description": "NC_012920.1(TRNH):n.1-1659del"},
                {"description": "NC_012920.1(TRNS2):n.1-1728del"},
                {"description": "NC_012920.1(TRNL2):n.1-1787del"},
                {"description": "NC_012920.1(TRNE):n.69+4195del"},
            ],
            "c": [
                {
                    "description": "NC_012920.1(ND4):c.-281del",
                    "reference": {"selector": {"id": "ND4"}},
                },
                {
                    "description": "NC_012920.1(ND5):c.-1858del",
                    "reference": {"selector": {"id": "ND5"}},
                },
                {
                    "description": "NC_012920.1(ND6):c.*3670del",
                    "reference": {"selector": {"id": "ND6"}},
                },
            ],
        },
        "gene_id": "ND4L",
        "selector_short": {
            "exon": {"g": [("10470", "10766")], "c": [("1", "297")]},
            "cds": {"g": [("10470", "10766")], "c": [("1", "297")]},
        },
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "protein selector unchanged"],
        "input": "NC_012920.1(ND4L):p.10del",
        "normalized": "NC_012920.1(YP_003024034.1):p.Leu10del",
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "regression", "crash"],
        "input": "NC_012920.1(ND4L):c.10+5del",
        "errors": ["EEXONBOUNDARY"],
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "gene as selector", "reverse strand"],
        "input": "NC_012920.1(ND6):c.10del",
        "normalized": "NC_012920.1(ND6):c.10del",
        "rna_description": "NC_012920.1(ND6):r.(10del)",
        "protein_description": "NC_012920.1(YP_003024037.1):p.(Ala4LeufsTer9)",
        "equivalent_descriptions": {
            "m": [{"description": "NC_012920.1:m.14664del"}],
            "c": [
                {
                    "description": "NC_012920.1(ND5):c.*516del",
                    "reference": {"selector": {"id": "ND5"}},
                }
            ],
            "n": [{"description": "NC_012920.1(TRNE):n.69+10del"}],
        },
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "reverse strand", "protein selector unchanged"],
        "input": "NC_012920.1(ND6):p.10del",
        "normalized": "NC_012920.1(YP_003024037.1):p.Val10del",
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "legacy v001 notation"],
        # Mutalyzer 2 style ND4L_v001 must still resolve, to the gene
        # itself now rather than its CDS/protein id (that's p.-only).
        "input": "NC_012920.1(ND4L_v001):c.10del",
        "normalized": "NC_012920.1(ND4L):c.10del",
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "bare CDS", "gene as selector", "m to c equivalent"],
        "input": "NC_012920.1:m.10479del",
        "normalized": "NC_012920.1:m.10479del",
        "equivalent_descriptions": {
            "n": [
                {"description": "NC_012920.1(TRNR):n.65+10del"},
                {"description": "NC_012920.1(TRNH):n.1-1659del"},
                {"description": "NC_012920.1(TRNS2):n.1-1728del"},
                {"description": "NC_012920.1(TRNL2):n.1-1787del"},
                {"description": "NC_012920.1(TRNE):n.69+4195del"},
            ],
            "c": [
                {
                    "description": "NC_012920.1(ND4L):c.10del",
                    "reference": {"selector": {"id": "ND4L"}},
                },
                {
                    "description": "NC_012920.1(ND4):c.-281del",
                    "reference": {"selector": {"id": "ND4"}},
                },
                {
                    "description": "NC_012920.1(ND5):c.-1858del",
                    "reference": {"selector": {"id": "ND5"}},
                },
                {
                    "description": "NC_012920.1(ND6):c.*3670del",
                    "reference": {"selector": {"id": "ND6"}},
                },
            ],
        },
        "to_test": True,
    },
    {
        "keywords": ["split CDS", "ribosomal slippage guard", "regression", "real gene"],
        "input": "NM_004152.3(OAZ1):c.10del",
        "errors": ["ECDSSLICES"],
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "non-coding", "tRNA", "gene as selector", "#100", "#120"],
        "input": "NC_012920.1(TRNL1):n.14A>G",
        "normalized": "NC_012920.1(TRNL1):n.14A>G",
        "gene_id": "TRNL1",
        "equivalent_descriptions": {
            "m": [{"description": "NC_012920.1:m.3243A>G"}],
            "n": [{"description": "NC_012920.1(RNR2):n.1559+14A>G"}],
        },
        "to_test": True,
    },
    {
        "keywords": ["mitochondrial", "non-coding", "rRNA", "gene as selector"],
        "input": "NC_012920.1(RNR1):n.14C>G",
        "normalized": "NC_012920.1(RNR1):n.14C>G",
        "gene_id": "RNR1",
        "equivalent_descriptions": {
            "m": [{"description": "NC_012920.1:m.661C>G"}],
            "n": [
                {"description": "NC_012920.1(TRNF):n.71+14C>G"},
                {"description": "NC_012920.1(TRNV):n.1-941C>G"},
                {"description": "NC_012920.1(RNR2):n.1-1010C>G"},
                {"description": "NC_012920.1(TRNL1):n.1-2569C>G"},
            ],
        },
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "1-letter to 3-letter"],
        # SELENON: UGA at codon 127 is recoded to selenocysteine (Sec/U),
        # not a stop. 1-letter "U" input must convert to 3-letter "Sec".
        "input": "NM_020451.3(NP_065184.2):p.N126_U127del",
        "normalized": "NM_020451.3(NP_065184.2):p.Asn126_Sec127del",
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "reference amino acid"],
        "input": "NM_020451.3(NP_065184.2):p.Sec127Cys",
        "normalized": "NM_020451.3(NP_065184.2):p.Sec127Cys",
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "translate past Sec"],
        # Deletion spans a region entirely past the first Sec codon (127);
        # translation must continue correctly through it, not stop there.
        "input": "NM_020451.3(NP_065184.2):p.Val200_His205del",
        "normalized": "NM_020451.3(NP_065184.2):p.Val200_His205del",
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "dna input", "upstream of Sec"],
        # DNA input can't reliably predict a protein consequence here, must
        # fail explicitly (p.?) regardless of variant position.
        "input": "NM_020451.3:c.100C>T",
        "protein_description": "NM_020451.3(NP_065184.2):p.?",
        "infos": ["IMRNAGENOMICTIP", "IINFRAMESTOPCODON"],
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "dna input", "on Sec codon"],
        "input": "NM_020451.3:c.380G>A",
        "protein_description": "NM_020451.3(NP_065184.2):p.?",
        "infos": ["IMRNAGENOMICTIP", "IINFRAMESTOPCODON"],
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "dna input", "downstream of Sec"],
        "input": "NM_020451.3:c.1770del",
        "protein_description": "NM_020451.3(NP_065184.2):p.?",
        "infos": ["IMRNAGENOMICTIP", "IINFRAMESTOPCODON"],
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "dna input", "genomic reference"],
        # Same check, but via a genomic reference + transcript selector.
        "input": "NG_009930.1(NM_020451.3):c.100C>T",
        "protein_description": "NG_009930.1(NP_065184.2):p.?",
        "infos": ["IINFRAMESTOPCODON"],
        "to_test": True,
    },
    {
        "keywords": ["protein", "selenocysteine", "dna input", "genomic reference"],
        "input": "NG_009930.1(NM_020451.3):c.1770del",
        "protein_description": "NG_009930.1(NP_065184.2):p.?",
        "infos": ["IINFRAMESTOPCODON"],
        "to_test": True,
    },
    {
        "keywords": ["rna", "duplication", "#99"],
        "input": "NM_003002.4:c.278dup",
        "rna_description": "NM_003002.4:r.(278dup)",
        "to_test": True,
    },
    {
        "keywords": ["rna", "duplication", "#99"],
        "input": "NM_003002.4:c.270_271dup",
        "rna_description": "NM_003002.4:r.(270_271dup)",
        "to_test": True,
    },
    {
        "keywords": ["rna", "duplication", "repeat", "#99"],
        "input": "NM_003002.4:c.100_102dup",
        "rna_description": "NM_003002.4:r.(100_102u[6])",
        "to_test": True,
    },
    {
        "keywords": ["rna", "exon boundary", "cancellation", "#99", "real correctness bug"],
        "input": "NG_008939.1(NM_000532.5):c.[429del;430_431insA]",
        "normalized": "NG_008939.1(NM_000532.5):c.[429del;430dup]",
        "rna_description": "NG_008939.1(NM_000532.5):r.(=)",
        # Different splice site detector here.
        "rna_description_alt": False,
        "to_test": True,
    },
    {
        "keywords": ["genomic RNA mol_type", "flat coding gene"],
        "input": "NC_003468.2(ANDVsLgp1):c.10del",
        "normalized": "NC_003468.2(ANDVsLgp1):c.10del",
        "protein_description": "NC_003468.2(NP_604473.1):p.(Tyr4IlefsTer19)",
        "to_test": True,
    },
    {
        "keywords": ["protein", "bare CDS", "sibling CDS", "no gene wrapper"],
        "input": "KJ082064.1(AHN50432.1):p.10del",
        "normalized": "KJ082064.1(AHN50432.1):p.Arg11del",
        "to_test": True,
    },
    {
        "keywords": ["mRNA missing transcript_id qualifier", "local id fallback"],
        "input": "NC_001806.2(HHV1gp00p76):c.10del",
        "normalized": "NC_001806.2(HHV1gp00p76):c.10del",
        "protein_description": "NC_001806.2(YP_009137074.1):p.(Arg4AlafsTer140)",
        "to_test": True,
    },
    {
        "keywords": ["gene without Name", "description as gene id"],
        "input": "NC_011507.2(VP1):c.10del",
        "normalized": "NC_011507.2(VP1):c.10del",
        "protein_description": "NC_011507.2(YP_002302227.1):p.(Tyr4ThrfsTer3)",
        "to_test": True,
    },
    {
        "keywords": ["gene split over several lines", "spliced gene without mRNA"],
        "input": "LC832987.1(NS1):c.1914del",
        "normalized": "LC832987.1(NS1):c.1914del",
        "protein_description": "LC832987.1(BFP69721.1):p.(Ser638ArgfsTer28)",
        "to_test": True,
    },
    {
        "keywords": ["pseudogene", "gene name selector", "transcribed pseudogene"],
        "input": "NR_163594.1(SSPOP):n.100del",
        "normalized": "NR_163594.1:n.103del",
        "to_test": True,
    },
    {
        "keywords": ["bare top-level ncRNA", "no gene"],
        "input": "NR_114042.1:n.10del",
        "normalized": "NR_114042.1:n.10del",
        "to_test": True,
    },
    {
        "keywords": ["no selector", "only coding selector", "other ncRNA selectors"],
        "input": "NG_009497.1:c.8682-19dup",
        "normalized": "NG_009497.1(NM_206933.2):c.8682-19dup",
        "to_test": True,
    },
    {
        "keywords": ["n. on a coding transcript", "converted to c. with a warning"],
        "input": "NM_003002.4:n.10del",
        "normalized": "NM_003002.4:c.-26del",
        "infos": ["INONCODINGCOORDINATESYSTEM"],
        "to_test": True,
    },
    {
        "keywords": ["mRNA record", "lone CDS", "record as c. selector"],
        "input": "AF188703.1:c.184C>T",
        "normalized": "AF188703.1:c.184C>T",
        "protein_description": "AF188703.1(AAF68854.1):p.(Gln62Ter)",
        "to_test": True,
    },
    {
        "keywords": ["mRNA record", "lone CDS", "CDS selector only for p."],
        "input": "AF188703.1(AAF68854.1):c.184C>T",
        "errors": ["ECOORDINATESYSTEMMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": ["no selector", "flat coding gene", "CDS not counted for c."],
        "input": "NC_003468.2:c.10del",
        "normalized": "NC_003468.2(ANDVsLgp1):c.10del",
        "to_test": True,
    },
    {
        "keywords": ["no selector", "flat coding gene", "gene and its CDS counted once"],
        "input": "NC_003468.2:p.Tyr4del",
        "normalized": "NC_003468.2(NP_604473.1):p.Tyr4del",
        "to_test": True,
    },
    {
        "keywords": ["no selector", "g. never takes a selector"],
        "input": "NC_003468.2:g.10del",
        "errors": ["ECOORDINATESYSTEMMISMATCH"],
        "to_test": True,
    },
    {
        "keywords": ["no selector", "only non-coding selector", "other mRNA selectors"],
        "input": "NG_008376.4:n.10del",
        "normalized": "NG_008376.4(NR_034118.2):n.10del",
        "to_test": True,
    },
    {
        "keywords": ["CDS with no protein_id", "gene and CDS sharing an id"],
        # rpL21 (pseudo CDS) once, although its gene and CDS have the same id.
        "input": "L78833.1:g.48950del",
        "normalized": "L78833.1:g.48950del",
        "equivalent_descriptions": {
            "c": [
                {
                    "description": "L78833.1(BRCA1):c.4357+2623del",
                    "reference": {"selector": {"id": "BRCA1"}},
                },
                {
                    "description": "L78833.1(rpL21):c.441del",
                    "reference": {"selector": {"id": "rpL21"}},
                },
            ]
        },
        "to_test": True,
    },
    # {
    #     "keywords": [
    #         "rna",
    #         "deletion",
    #         "genomic",
    #         "mRNA",
    #         "same intron",
    #         "plus strand",
    #     ],
    #     "input": "NG_012337.3(NM_003002.4):c.52+8_53-8del",
    #     "normalized": "NG_012337.3(NM_003002.4):c.52+8_53-8del",
    #     "rna_description": "NG_012337.3(NM_003002.4):r.=",
    #     "protein_description": "NG_012337.3(NP_002993.1):p.(=)",
    #     "infos": ["IVARIANTDISCARDED"],
    #     "to_test": True,
    # },
    # {
    #     "keywords": [
    #         "rna",
    #         "deletion",
    #         "genomic",
    #         "mRNA",
    #         "intron - intron",
    #         "same intron",
    #         "minus strand",
    #     ],
    #     "input": "NG_012337.3(NM_012459.4):c.84+8_85-8del",
    #     "normalized": "NG_012337.3(NM_012459.4):c.84+8_85-8del",
    #     "rna_description": "NG_012337.3(NM_012459.4):r.(=)",
    #     "protein_description": "NG_012337.3(NP_036591.3):p.(=)",
    #     "infos": ["IVARIANTDISCARDED"],
    #     "to_test": True,
    # },
    # {
    #     "keywords": [
    #         "rna",
    #         "deletion",
    #         "genomic",
    #         "mRNA",
    #         "intron - intron",
    #         "plus strand",
    #     ],
    #     "input": "NG_012337.3(NM_003002.4):c.52+8_169+8del",
    #     "normalized": "NG_012337.3(NM_003002.4):c.52+8_169+8del",
    #     "rna_description": "NG_012337.3(NM_003002.4):r.(55_171del)",
    #     "protein_description": "NG_012337.3(NP_002993.1):p.(Leu19_Ser57del)",
    #     "infos": ["ISPLICESITEREMOVED"],
    #     "to_test": True,
    # },
    # {
    #     "keywords": [
    #         "rna",
    #         "deletion",
    #         "genomic",
    #         "mRNA",
    #         "intron - intron",
    #         "minus strand",
    #     ],
    #     "input": "NG_012337.3(NM_012459.4):c.84+8_*503del",
    #     "normalized": "NG_012337.3(NM_012459.4):c.84+9_*504del",
    #     "rna_description": "NG_012337.3(NM_012459.4):r.85_*495del",
    #     "protein_description": "NG_012337.3(NP_036591.3):p.(Met1_Gln28dup)",
    #     "infos": ["ISPLICESITEREMOVED"],
    #     "to_test": True,
    # },
    # {
    #     "keywords": [
    #
    #     ],
    #     "input": "",
    #     "normalized": "",
    #     "genomic": "",
    #     "to_test": False,
    # },
]

TESTS_ALL = M2_TESTS + TESTS


OTHER = [
    ("NG_012337.1(SDHD_v001):c.274G>T", "NG_012337.1:g.7125G>T"),
    # ('NG_012337.1(NM_003002.2):c.274G>T',
    #  'NG_012337.1:g.7125G>T'),
    # Roll
    # ----
    # We should roll.
    ("NM_003002.4:c.273del", "NM_003002.4:n.309del"),
    # We cannot roll, we are at the end.
    ("NM_003002.4:c.274del", "NM_003002.4:n.309del"),
    # We can roll but should not, because it is over a splice site.
    ("NM_000088.3:c.333del", "NM_000088.3:n.459del"),
    # We can roll two positions, but should roll only one because
    # otherwise it is over a splice site.
    ("NM_000088.3:c.368del", "NM_000088.3:n.495del"),
    # We can roll and should, we stay in the same exon.
    ("NM_000088.3:c.334del", "NM_000088.3:n.461del"),
    # ('NG_012337.1:c.274G>T',
    #  'NG_012337.1:g.7125G>T'),
    # ('NC_000024.10(PRY_v001):c.948delC',
    #  'NC_000024.10:g.22514574del'),
    # ('NC_000024.10(XR_001756027.1):c.948del',
    #  'NC_000024.10:g.1352647del'),
    # ('NC_000001.11(ZRANB2-AS1_v001):c.948delC',
    #  'NC_000001.11:g.71047454del'),
    # ('NC_000001.11(NR_038420.1):c.948delC',
    #  'NC_000001.11:g.71047454del'),
    # ('NG_009497.1(LOC102723833_v001):c.8682-19dup',
    #  'NG_009497.1:g.561208dup'),
    # ('NM_003002.4:c.5762_5763insNG_009113.2:g.91138_91274',
    #  'NG_009497.1:g.561208dup'),
    # ('NG_009113.2:g.575_576insNG_009113.2:g.9118_9127',
    #  'NG_009113.2:g.575_576insGGAGGCAGAG'),
    # ('NG_009113.2:g.575_576insNG_009497.1:g.9118_9127',
    #  'NG_009113.2:g.575_576insAGTTGGACTG'),
    # ('NG_017013.2(NM_001126118.1):c.100-10del',
    #  'Offset may not be from position 100 because this is not an exon boundary.'),
    # ('NG_017013.2(NM_001126118.1):c.259del',
    #  ''),
]
