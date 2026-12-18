# Migration from the earlier RRA workflow

CrossMet-PMN 0.7.x uses a Python ranking package with R adapters for the supported raw-expression recipes. Supply the complete measurable gene set and its reference components. The integrated score is a ranking quantity; the RRA workflow in repository history used a different statistic and a threshold-selected gene list.

Choose a processed-input example to reproduce a reference ranking. Choose a CEL recipe to generate new expression statistics with the specified preprocessing. The [input guide](input-contract.md) lists the contrasts required by the joint and source profiles.
