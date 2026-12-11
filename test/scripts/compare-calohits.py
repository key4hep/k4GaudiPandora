#!/usr/bin/env python
#
# Copyright (c) 2020-2024 Key4hep-Project.
#
# This file is part of Key4hep.
# See https://key4hep.github.io/key4hep-doc/ for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

# A simple script to compare the hits from the Gaudi and Marlin output
import argparse
import math
from podio.root_io import Reader

parser = argparse.ArgumentParser(description="Compare hits from Gaudi and Marlin")
parser.add_argument(
    "--gaudi-file", default="output_calo_digi.root", help="Gaudi output file"
)
parser.add_argument(
    "--marlin-file", default="output_REC.edm4hep.root", help="Marlin output file"
)

parser.add_argument(
    "--gaudi-collections",
    default=[
        "GaudiECALBarrel",
        "GaudiECALEndcap",
        "GaudiHCALBarrel",
        "GaudiHCALEndcap",
        "GaudiHCALRing",
    ],
    nargs="+",
    help="Gaudi hits collection",
)

parser.add_argument(
    "--marlin-collections",
    default=[
        "ECALBarrel",
        "ECALEndcap",
        "HCALBarrel",
        "HCALEndcap",
        "HCALOther",
    ],
    nargs="+",
    help="Marlin hits collection",
)

parser.add_argument(
    "--gaudi-relation",
    default=[
        "GaudiRelationCaloHit",
    ],
    nargs="+",
    help="Gaudi relation collection",
)

parser.add_argument(
    "--marlin-relation",
    default=[
        "RelationCaloHit",
    ],
    nargs="+",
    help="Marlin relation collection",
)

parser.add_argument(
    "--relation-collections-are-merged",
    action="store_true",
    default=False,
    help="If the relation collections are merged in the Gaudi output, then the IDs are not the same as in Marlin since they come from different collections",
)


args = parser.parse_args()

reader_gaudi = Reader(args.gaudi_file)
reader_marlin = Reader(args.marlin_file)

events_gaudi = reader_gaudi.get("events")
events_marlin = reader_marlin.get("events")

for i, frame_gaudi in enumerate(events_gaudi):
    frame_marlin = events_marlin[i]
    for collection_marlin, collection_gaudi in zip(
        args.marlin_collections, args.gaudi_collections
    ):
        print(
            f'Checking collection "{collection_marlin}" (Marlin) and "{collection_gaudi}" (Gaudi)'
        )
        hits_gaudi = frame_gaudi.get(collection_gaudi)
        hits_marlin = frame_marlin.get(collection_marlin)
        print(f"Checking event {i} with {len(hits_gaudi)} hits")
        assert len(hits_gaudi) == len(
            hits_marlin
        ), f"Number of hits differ: {len(hits_gaudi)} vs {len(hits_marlin)}"
        for j, (hit_gaudi, hit_marlin) in enumerate(zip(hits_gaudi, hits_marlin)):
            print(f"Checking hit {j}")
            for attr in [
                "CellID",
                "Energy",
                "EnergyError",
                "Time",
                "Position",
                # "Type",
            ]:
                val_gaudi = getattr(hit_gaudi, f"get{attr}")()
                val_marlin = getattr(hit_marlin, f"get{attr}")()
                if attr == "Time":
                    # The time of flight correction subtracted from the hit time can differ
                    # by a float ULP between builds (e.g. FMA contraction), 10 fs is far
                    # below any timing resolution
                    assert math.isclose(
                        val_gaudi, val_marlin, rel_tol=0, abs_tol=1e-5
                    ), f"{attr} differ for hit {j}: {val_gaudi} vs {val_marlin}"
                else:
                    assert (
                        val_gaudi == val_marlin
                    ), f"{attr} differ for hit {j}: {val_gaudi} vs {val_marlin}"

    for relation_marlin, relation_gaudi in zip(
        args.marlin_relation, args.gaudi_relation
    ):
        print(
            f'Checking relation "{relation_marlin}" (Marlin) and "{relation_gaudi}" (Gaudi)'
        )
        relations_gaudi = frame_gaudi.get(relation_gaudi)
        relations_marlin = frame_marlin.get(relation_marlin)
        print(f"Checking event {i} with {len(relations_gaudi)} relations")
        assert len(relations_gaudi) == len(
            relations_marlin
        ), f"Number of relations differ: {len(relations_gaudi)} vs {len(relations_marlin)}"

        # Let's sort the relations from Marlin since they are not sorted
        rel = dict(
            [
                (relation_marlin.getFrom().id().index, relation_marlin)
                for relation_marlin in relations_marlin
            ]
        )
        sorted_relations_marlin = [r for _, r in sorted(rel.items())]

        counter = 0
        id = -1
        for j, (relation_gaudi, relation_marlin) in enumerate(
            zip(relations_gaudi, sorted_relations_marlin)
        ):
            print(f"Checking relation {j}")
            if not args.relation_collections_are_merged:
                print(relation_gaudi.getFrom().id().index)
                print(relation_marlin.getFrom().id().index)
                print(relation_gaudi.getTo().id().index)
                print(relation_marlin.getTo().id().index)
                assert (
                    relation_gaudi.getFrom().id().index
                    == relation_marlin.getFrom().id().index
                ), f"From differ for relation {j}: {relation_gaudi.getFrom().id().index} vs {relation_marlin.getFrom().id().index}"
                assert (
                    relation_gaudi.getTo().id().index
                    == relation_marlin.getTo().id().index
                ), f"To differ for relation {j}: {relation_gaudi.getTo().id().index} vs {relation_marlin.getTo().id().index}"
            else:
                if id == -1:
                    id = relation_gaudi.getFrom().id().collectionID
                elif id != relation_gaudi.getFrom().id().collectionID:
                    id = relation_gaudi.getFrom().id().collectionID
                    counter = j
                assert (
                    relation_gaudi.getFrom().id().index + counter
                    == relation_marlin.getFrom().id().index
                ), f"From differ for relation {j}: {relation_gaudi.getFrom().id().index} vs {relation_marlin.getFrom().id().index}"
