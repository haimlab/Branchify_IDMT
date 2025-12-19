"""
branchify.py
@Autor: Rohith Rao Vujjini
"""
import sys, threading
sys.setrecursionlimit(10**7) # max depth of recursion
threading.stack_size(2**27)  # new thread will get stack of such size
from re import compile
from Bio import Phylo
DEFAULT_THRESHOLD = 0.004

# --- UTILITY FUNCTIONS (previously from src.Util) ---
ACCESSION_MATCHER = compile(r'[A-Za-z]{2}\d{6}|[A-Za-z]\d{5}|[A-Za-z]{3}\d{5}')

def get_accession(string):
    """
    Extract accession from the given string, returns the first match if there are multiple matches
    """
    matches = ACCESSION_MATCHER.findall(string)
    return matches[0] if matches else string  # Return original string if no match found

class StdoutRedirector:
    """
    Context Manager to handle redirection of stdout
    """
    def __init__(self, redirect_dest):
        self.__original_stdout = sys.stdout
        self.__redirect_dest = open(redirect_dest, 'w') if isinstance(redirect_dest, str) else sys.stdout

    def __enter__(self):
        sys.stdout = self.__redirect_dest

    def __exit__(self, *args):
        if sys.stdout != self.__original_stdout:
            sys.stdout.close()
        sys.stdout = self.__original_stdout

# --- CONFIGURATION ---
# Set your inputs here:
in_file_name = "/Volumes/rdss_hhaim/LAB PROJECTS/474-476/Branchify B + IDMT/Branchify/Inputs/B_Branchify_Rooted.nwk"  # Path to input newick file
threshold = 0.2  # Threshold value (or None to use DEFAULT_THRESHOLD)
out_file_name = "output_new.txt"  # Output file name (or None to print to stdout)



class Group:
    """
    to store temporary results during branchify algorithm
    """
    def __init__(self, ids, depth):
        self.ids = ids
        self.depth = depth

def branchify_tree(tree, thresh=DEFAULT_THRESHOLD):
    """
    computes branches bottom up. groups are sub-trees where distance from
    root to furthest node is no more than threshold
    :param tree: a BioPython Tree instance
    :param thresh: threshold
    :return: list of groups
    """
    groups = __branchify_tree_help(tree.root, thresh)
    return [g.ids for g in groups]


def __branchify_tree_help(root, thresh=DEFAULT_THRESHOLD):
    if len(root.clades) == 0:
        return [Group([get_accession(root.name)], root.branch_length)]
    glists = [__branchify_tree_help(node, thresh) for node in root.clades]
    collapsed = Group([], 0)
    res = []
    for glist in glists:
        if len(glist) == 1 and glist[0].depth + root.branch_length < thresh:
            collapsed.ids += glist[0].ids
            collapsed.depth = max(collapsed.depth, glist[0].depth + root.branch_length)
        else:
            res += glist
    if len(collapsed.ids) > 0:
        res.append(collapsed)
    return res


def main():
    """
    entry point
    """
    # Use configuration variables set at the top of the file
    # compute the branches using tree method (for newick files)
    threshold_value = threshold if threshold is not None else DEFAULT_THRESHOLD
    with open(in_file_name) as f:
        branches = branchify_tree(Phylo.read(f, 'newick'), threshold_value)
    # noinspection PyTypeChecker
    branches = sorted(branches, key=len, reverse=True)

    i = 0  # group number
    with StdoutRedirector(out_file_name):
        for branch in branches:
            print(f'Group_{str(i)}_{str(len(branch))}:')
            i += 1
            for b in branch:
                print(b)
            print()


if __name__ == '__main__':
    main()
