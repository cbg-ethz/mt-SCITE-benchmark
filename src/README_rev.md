;; This buffer is for text that is not saved, and for Lisp evaluation.
;; To create a file, visit it with ‘C-x C-f’ and enter text in its buffer.

Plan

Adapt the simulations given feedback from reviewers

1) Resample genotype frequencies

In the existing simulation, we generate a mutation tree and the genotype frequencies along it once. Then we simulate the read counts based on the genotype frequencies. However, the genotype frequencies should vary for every cell. Thus when drawing read counts for every cell, first resample the genotype frequencies for that cell (using the same beta distribution as used previously) and then draw the read counts.

2) Add simulation for demonstrating the robustness to ISA

Create a new simulation function, simulation_isa.py, that simulates a mutation tree as done previously. Then, it randomly picks a mutation node x (not the root node!), duplicates that node and adds is to a different part of the tree. theTo satisfy the requirements of a new parallel mutation, the new node cannot be a sibling node to x, cannot be a direct parent to x and cannot be a child of x.

This simulation should only be done for 10 mutations and 500 cells.

3) Add simulation scenario with coverage of 50.
Repeat the original simulation for 10 mutations and 500 cells and sequencing coverage 50.

