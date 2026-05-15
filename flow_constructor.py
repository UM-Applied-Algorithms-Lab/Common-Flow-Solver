import networkx as nx
import random
import CommonFlowDecomp
from itertools import chain
import utils
import time
import json
import multiprocessing as mp
import copy
from concurrent.futures import ProcessPoolExecutor, TimeoutError as FuturesTimeout
import os
from pathlib import Path
import argparse

"""
Building Graphs
"""

def generate_weights(weights, length):
    weights = list(weights)
    while len(weights) < length:
        weights.append(0) 
    random.shuffle(weights)
    return weights
   
def find_max_paths(directory):
    sizes_map = {}
    graphs_map = {}
    duplicate_paths_map = {}
    weights = []
    
    for file_path in directory.iterdir():
        if file_path.name.endswith("truth"):
            with open(file_path, "r") as f:
                contents = f.read().split("\n")
                i = 0
                while i < len(contents):
                    graph_name = contents[i][-15:].strip()
                    i += 1
                    paths = []
                    path_weights = {}
                    duplicates = {}

                    while i < len(contents) and contents[i] != "" and contents[i][0] != "#":
                        p = contents[i]
                        if p != "":
                            p = p.split()
                            path = tuple(p[1:])
                            weight = int(p[0])

                            if path in path_weights:
                                duplicates.setdefault(path, [path_weights[path]])
                                duplicates[path].append(weight)
                            else:
                                path_weights[path] = weight
                                paths.append(path)

                        i += 1

                    if file_path.name == "1.truth":
                        weights.extend(path_weights[path] for path in paths)

                    unique_count = len(paths)
                    if unique_count > 1 and graph_name not in sizes_map:
                        sizes_map[graph_name] = unique_count
                        graphs_map[graph_name] = paths
                        duplicate_paths_map[graph_name] = duplicates
                    elif unique_count > 1 and sizes_map[graph_name] < unique_count:
                        sizes_map[graph_name] = unique_count
                        graphs_map[graph_name] = paths
                        duplicate_paths_map[graph_name] = duplicates

    return graphs_map, sizes_map, weights, duplicate_paths_map
    
def build_graphs(graphs_map, sizes_map, extracted_weights, num_flows):
    total = sum(sizes_map[k] for k in sizes_map)
    
    weights = generate_weights(extracted_weights, total)
    weights_list = []    
    
    for i in range(num_flows):
        random.shuffle(weights)
        weights_list.append(copy.deepcopy(weights))
    weights_list = [list(map(int, group)) for group in zip(*weights_list)]  
    
    common_graphs = []
    individual_graphs = []
    adjusted_num_flows_list = []
    ground_truth_paths_list = []
    path_flows_list = []
    
    path_index = 0
    for graph in graphs_map:
        g = nx.DiGraph()
        g.graph["label"] = graph
        flow_graphs = [nx.DiGraph() for _ in range(num_flows)]
        ground_truth_paths = []
        path_flows = []
        template = [0] * num_flows
        for p in graphs_map[graph]:
            weight_vector = weights_list[path_index]
            if any(v != 0 for v in weight_vector):
                ground_truth_paths.append(list(p))
                path_flows.append(weight_vector)
                for j, v in enumerate(weight_vector):
                    if v != 0:
                        template[j] = 1
                for i in range(len(p)-1):
                    if not g.has_edge(p[i], p[i+1]):
                        g.add_edge(p[i], p[i+1], flow=weight_vector.copy())
                        for j, gp in enumerate(flow_graphs):
                            gp.add_edge(p[i], p[i+1], flow=[weight_vector[j]])
                    else:
                        for j in range(num_flows):
                            g[p[i]][p[i+1]]["flow"][j] += weight_vector[j]
                        for j, gp in enumerate(flow_graphs):
                            gp[p[i]][p[i+1]]["flow"][0] += weight_vector[j]
            path_index += 1
            
        if not utils.is_decomposed(g, num_flows, '0') and g.number_of_edges() > 0: 
            common_graphs.append(g)
            individual_graphs.append(flow_graphs)
            adjusted_num_flows_list.append(sum(template))
            ground_truth_paths_list.append(ground_truth_paths)
            path_flows_list.append(path_flows)

    return common_graphs, individual_graphs, ground_truth_paths_list, path_flows_list, adjusted_num_flows_list
  
"""

Solver Workers

"""

def _solve_worker(kwargs):
    """Runs in a separate process."""
    solver = CommonFlowDecomp.CommonFlowDecomp(**kwargs)
    return solver.solve(output=True)

def make_executor():
    return ProcessPoolExecutor(max_workers=1)

def solve_with_timeout(executor_holder, kwargs, timeout_seconds):
    future = executor_holder['executor'].submit(_solve_worker, kwargs)
    try:
        return future.result(timeout=timeout_seconds), executor_holder
    except FuturesTimeout:
        executor_holder['executor'].shutdown(wait=False, cancel_futures=True)
        executor_holder['executor'] = make_executor()  # fresh process
        return (None, None, None, None), executor_holder
    except Exception as e:
        print(f"Solver error: {e}")
        return (None, None, None, None), executor_holder

"""
Computing Metrics
"""

def count_recovered_ground_truth_paths(ground_truth_paths, decomposition):
    count = 0
    for gp in ground_truth_paths:
        for dp in decomposition:
            if gp == dp:
                count += 1
                break
    return count

def count_unique_paths(G, source):
    U = {v: 0 for v in G.nodes()}
    U[source] = 1

    for v in nx.topological_sort(G):
        for nxt in G.successors(v):
            U[nxt] += U[v]
    sink = next(v for v in G.nodes() if G.out_degree(v) == 0)
    return U[sink]

def f1(recovered, extra, total):
    precision = recovered / (recovered + extra) if (recovered + extra) else 0
    recall = recovered / total if total else 0
    return 2 * precision * recall / (precision + recall) if (precision + recall) else 0

def calculate_metrics(
    common_flow,
    common_flow_paths,
    common_flow_time, 
    graph_name,
    ground_truth_paths,
    safe_paths_common_flow_paths,
    safe_paths_total_time,
    safe_paths_num_edges_fixed,
    safe_seqs_common_flow_paths,
    safe_seqs_total_time,
    safe_seqs_num_edges_fixed,
    both_safe_common_flow_paths,
    both_safe_both_num_edges_fixed,
    both_safe_full_time,
    flow_paths,
    flow_times,
    real_paths,
    real_weights,
    real_flow_count,
    greedy_paths,
    greedy_time,
    common_weights,
    greedy_weights,
    flow_weights,
):
    unique_paths = [
        list(t)
        for t in dict.fromkeys(map(tuple, chain.from_iterable(flow_paths)))
    ]

    # Common flow
    recovered_common = count_recovered_ground_truth_paths(real_paths, common_flow_paths)
    extra_common     = len(common_flow_paths) - recovered_common

    # Safe paths metrics
    recovered_safe_paths = count_recovered_ground_truth_paths(real_paths, safe_paths_common_flow_paths)
    extra_safe_paths     = len(safe_paths_common_flow_paths) - recovered_safe_paths

    # Safe seqs metrics
    recovered_safe_seqs = count_recovered_ground_truth_paths(real_paths, safe_seqs_common_flow_paths)
    extra_safe_seqs     = len(safe_seqs_common_flow_paths) - recovered_safe_seqs

    # Both safe metrics
    recovered_both_safe = count_recovered_ground_truth_paths(real_paths, both_safe_common_flow_paths)
    extra_both_safe     = len(both_safe_common_flow_paths) - recovered_both_safe

    # Union metrics
    recovered_union = count_recovered_ground_truth_paths(real_paths, unique_paths)
    extra_union     = len(unique_paths) - recovered_union

    # Greedy metrics
    recovered_greedy = count_recovered_ground_truth_paths(real_paths, greedy_paths)
    extra_greedy     = len(greedy_paths) - recovered_greedy

    n_truth = len(real_paths)

    results = {
        "Graph Name": graph_name,
        "Number of Template Paths": len(ground_truth_paths),
        "Number of Ground Truth Paths": n_truth,
        "Adjusted D": real_flow_count,
        "Ground Truth Paths": real_paths,
        "Ground Truth Path Abundances": real_weights,

        # Common flow
        "Common Precision":  recovered_common / (recovered_common + extra_common) if (recovered_common + extra_common) else 0,
        "Common Recall":     recovered_common / n_truth if n_truth else 0,
        "Common F1-Score":   f1(recovered_common, extra_common, n_truth),
        "Common Recovered":  recovered_common,
        "Common Extra":      extra_common,
        "Common Time":       common_flow_time,
        "Common Paths":      common_flow_paths,
        "Common Weights":    common_weights,

        # Safe paths
        "Safe Paths Precision":  recovered_safe_paths / (recovered_safe_paths + extra_safe_paths) if (recovered_safe_paths + extra_safe_paths) else 0,
        "Safe Paths Recall":     recovered_safe_paths / n_truth if n_truth else 0,
        "Safe Paths F1-Score":   f1(recovered_safe_paths, extra_safe_paths, n_truth),
        "Safe Paths Recovered":  recovered_safe_paths,
        "Safe Paths Extra":      extra_safe_paths,
        "Safe Paths Time":       safe_paths_total_time,
        "Safe Paths Num Edges Fixed": safe_paths_num_edges_fixed,

        # Safe seqs
        "Safe Seqs Precision":  recovered_safe_seqs / (recovered_safe_seqs + extra_safe_seqs) if (recovered_safe_seqs + extra_safe_seqs) else 0,
        "Safe Seqs Recall":     recovered_safe_seqs / n_truth if n_truth else 0,
        "Safe Seqs F1-Score":   f1(recovered_safe_seqs, extra_safe_seqs, n_truth),
        "Safe Seqs Recovered":  recovered_safe_seqs,
        "Safe Seqs Extra":      extra_safe_seqs,
        "Safe Seqs Time":       safe_seqs_total_time,
        "Safe Seqs Num Edges Fixed": safe_seqs_num_edges_fixed,

        # Both safe
        "Both Safe Precision":  recovered_both_safe / (recovered_both_safe + extra_both_safe) if (recovered_both_safe + extra_both_safe) else 0,
        "Both Safe Recall":     recovered_both_safe / n_truth if n_truth else 0,
        "Both Safe F1-Score":   f1(recovered_both_safe, extra_both_safe, n_truth),
        "Both Safe Recovered":  recovered_both_safe,
        "Both Safe Extra":      extra_both_safe,
        "Both Safe Time":       both_safe_full_time,
        "Both Safe Num Edges Fixed": both_safe_both_num_edges_fixed,

        # Union of all flows
        "Union Precision":  recovered_union / (recovered_union + extra_union) if (recovered_union + extra_union) else 0,
        "Union Recall":     recovered_union / n_truth if n_truth else 0,
        "Union F1-Score":   f1(recovered_union, extra_union, n_truth),
        "Union Recovered":  recovered_union,
        "Union Extra":      extra_union,
        "Union Time":       flow_times,
        "Union Paths":      unique_paths,
        "Union Weights":    flow_weights,

        # Greedy
        "Greedy Precision":  recovered_greedy / (recovered_greedy + extra_greedy) if (recovered_greedy + extra_greedy) else 0,
        "Greedy Recall":     recovered_greedy / n_truth if n_truth else 0,
        "Greedy F1-Score":   f1(recovered_greedy, extra_greedy, n_truth),
        "Greedy Recovered":  recovered_greedy,
        "Greedy Extra":      extra_greedy,
        "Greedy Time":       greedy_time,
        "Greedy Paths":      greedy_paths,
        "Greedy Weights":    greedy_weights,

        "u(t)": count_unique_paths(common_flow, '0'),
    }
    
    return [results]
    

"""
Core Running Logic
"""


def run_common_tests(g, num_flows, executor_holder, time_limit):
    t0 = time.perf_counter()
    common_kwargs = {"G": g, "num_flows": num_flows,
                    "flow_attr": "flow", "subpath_constr": []}
    res, executor_holder = solve_with_timeout(executor_holder, common_kwargs, time_limit)
    common_flow_time = time.perf_counter() - t0
    return res[0], res[3], common_flow_time, executor_holder

def run_common_tests_with_safe_paths(g, num_flows, executor_holder, time_limit):
    t0 = time.perf_counter()
    common_kwargs = {"G": g, "num_flows": num_flows, "flow_attr": "flow", "subpath_constr": [], "use_safe_paths": True}
    res, executor_holder = solve_with_timeout(executor_holder, common_kwargs, time_limit)
    
    if res[0] is None:
        return None, None, None, None, None, None
    
    common_flow_paths = res[0]
    num_edges_fixed = res[2]
    total_time = time.perf_counter() - t0
    return None, None, common_flow_paths, total_time, num_edges_fixed, executor_holder

def run_common_tests_with_safe_seqs(g, num_flows, executor_holder, time_limit):
    t0 = time.perf_counter()
    common_kwargs = {"G": g, "num_flows": num_flows, "flow_attr": "flow", "subpath_constr": [], "use_safe_sequences": True}
    res, executor_holder = solve_with_timeout(executor_holder, common_kwargs, time_limit)
    
    if res[0] is None:
        return None, None, None, None, None, None
    
    common_flow_paths = res[0]
    num_edges_fixed = res[2]
    total_time = time.perf_counter() - t0
    return None, None, common_flow_paths, total_time, num_edges_fixed, executor_holder

def run_common_tests_with_both_safe(g, num_flows, executor_holder, time_limit, safe_seqs, just_safe_seq_time, safe_paths, just_safe_paths_time):
    t0 = time.perf_counter()
    
    common_kwargs = {"G": g, "num_flows": num_flows, "flow_attr": "flow", "subpath_constr": [], "use_safe_paths": True, "use_safe_sequences": True}
    
    res, executor_holder = solve_with_timeout(executor_holder, common_kwargs, time_limit)

    if res[0] is None:
        return None, None, None, None

    common_flow_paths = res[0]
    num_edges_fixed = res[2]
    full_time = time.perf_counter() - t0
    return common_flow_paths, num_edges_fixed, full_time, executor_holder
    
def run_individual_tests(graphs, executor_holder, time_limit):
    flow_paths = []
    weights = []
    t0 = time.perf_counter()
    for gp in graphs:
        ind_kwargs = {"G": gp, "num_flows": 1,
                        "flow_attr": "flow", "subpath_constr": []}
                        
        res, executor_holder = solve_with_timeout(executor_holder, ind_kwargs, time_limit)
        
        if res[0] is None:
            return None, None, None, None
    
        flow_paths.append(res[0])
        weights.append(res[3])
        
    flow_times = time.perf_counter() - t0
    return flow_paths, weights, flow_times, executor_holder

def run_greedy_tests(graph, num_flows, executor_holder, time_limit):
    t0 = time.perf_counter()
    greedy_args = {"G": graph, "num_flows": num_flows,
                    "flow_attr": "flow", "greedy_width_solve":True}
    res, executor_holder = solve_with_timeout(executor_holder, greedy_args, time_limit)
    
    if res[0] == None:
        return None, None, None, None
    
    paths, weights = res[0], res[3]

    greedy_time = time.perf_counter() - t0    
    return paths, weights, greedy_time, executor_holder

def log_results(timed_out, graph_name, num_batches, results_file, results_list, graph_count, results):
    if timed_out:
        print(f"Graph: {graph_name} took too long!")
    elif len(results_list) == num_batches:
        for r in results_list:
            results.append(r)
            json.dump(r, results_file)
            results_file.write("\n")
            results_file.flush()
    return graph_count+1

def run_tests(directory_path, num_flows=5, num_batches=3, output_file_path="results.jsonl", time_limit=30*60):
    directory = Path(directory_path)
    graphs_map, sizes_map, weights, _ = find_max_paths(directory)
    common_graphs_list, individual_graphs_list, real_paths_list, real_weights_list, real_flow_count_list = build_graphs(graphs_map, sizes_map, weights, num_flows)
    results = []
    with open(output_file_path, "a") as results_file:
        graph_count = 0
        for common_flow, individual_graphs, real_paths, real_weights, real_flow_count in zip(
            common_graphs_list, individual_graphs_list, real_paths_list, real_weights_list, real_flow_count_list
        ):
            graph_name = common_flow.graph["label"]
            ground_truth_paths = graphs_map[graph_name]
            print("Attempting to Decompose:", graph_name)
            executor_holder = {'executor': make_executor()}
            try:
                results_list = []
                for i in range(num_batches):
                    common_flow_paths, common_weights, common_flow_time, executor_holder = run_common_tests(
                        copy.deepcopy(common_flow), num_flows, executor_holder, time_limit)

                    if common_flow_paths is None:
                        break
                    safe_paths, just_safe_paths_time, safe_paths_common_flow_paths, safe_paths_total_time, safe_paths_num_edges_fixed, executor_holder = run_common_tests_with_safe_paths(
                        copy.deepcopy(common_flow), num_flows, executor_holder, time_limit)

                    if safe_paths_common_flow_paths is None:
                        break
                    safe_seqs, just_safe_seq_time, safe_seqs_common_flow_paths, safe_seqs_total_time, safe_seqs_num_edges_fixed, executor_holder = run_common_tests_with_safe_seqs(
                        copy.deepcopy(common_flow), num_flows, executor_holder, time_limit)
                    if safe_seqs_common_flow_paths is None:
                        break
                    both_safe_common_flow_paths, both_safe_both_num_edges_fixed, both_safe_full_time, executor_holder = run_common_tests_with_both_safe(
                        copy.deepcopy(common_flow), num_flows, executor_holder, time_limit,
                        safe_seqs, just_safe_seq_time, safe_paths, just_safe_paths_time)

                    if both_safe_common_flow_paths is None:
                        break
                    flow_paths, flow_weights, flow_times, executor_holder = run_individual_tests(
                        copy.deepcopy(individual_graphs), executor_holder, time_limit)
                    if flow_paths is None:
                        break
                    greedy_paths, greedy_weights, greedy_time, executor_holder = run_greedy_tests(copy.deepcopy(common_flow), num_flows, executor_holder, time_limit)

                    if greedy_paths is None:
                        break
                    results_list.extend(
                        calculate_metrics(common_flow,
                            common_flow_paths, common_flow_time,
                            graph_name, ground_truth_paths,
                            safe_paths_common_flow_paths, safe_paths_total_time, safe_paths_num_edges_fixed,
                            safe_seqs_common_flow_paths, safe_seqs_total_time, safe_seqs_num_edges_fixed,
                            both_safe_common_flow_paths, both_safe_both_num_edges_fixed, both_safe_full_time,
                            flow_paths, flow_times,
                            real_paths, real_weights, real_flow_count,
                            greedy_paths, greedy_time,
                            common_weights,
                            greedy_weights,
                            flow_weights,
                        )
                    )
                if len(results_list) == num_batches:
                    graph_count = log_results(False, graph_name, num_batches, results_file, results_list, graph_count, results)
            except Exception as e:
                import traceback
                traceback.print_exc()
            finally:
                executor_holder['executor'].shutdown(wait=False)
                
def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--species",    required=True,
                        choices=["human", "mouse", "salmon", "zebrafish"])
    parser.add_argument("--num-flows",  type=int, required=True)
    parser.add_argument("--parent",     default="")
    parser.add_argument("--output-dir", default=None,
                        help="Where to write .jsonl files (defaults to --parent)")
    return parser.parse_args()
 
if __name__ == "__main__":
    args = parse_args()
 
    species   = args.species
    num_flows = args.num_flows
    parent    = args.parent
 
    directory  = os.path.join(parent, "catfish-data", "data", "rnaseq", species)
    output_dir = args.output_dir if args.output_dir else parent
    output_file = os.path.join(output_dir, f"{num_flows}_flows_{species}.jsonl")
 
    print(f"species={species}  num_flows={num_flows}")
    print(f"input dir : {directory}")
    print(f"output    : {output_file}")
 
    run_tests(
        directory,
        num_flows=num_flows,
        num_batches=1,
        output_file_path=output_file,
        time_limit=10 * 60,
    )