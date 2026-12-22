import ROOT
ROOT.gROOT.SetBatch(True)
import fedrarootlogon
import rootUtils as ut
from array import array
from pathlib import Path
from collections import defaultdict

from utils.cell_geometry import *

from argparse import ArgumentParser
parser = ArgumentParser()
parser.add_argument("--input_fedra",  dest="fedra_fname",  type=str, required=True)
parser.add_argument("--output_dir", dest="output_dir", type=str, required=True)
parser.add_argument("--temp_output", dest="temp_output_file", type=str, required=True)
parser.add_argument("--workdir", dest="work_dir", default="/afs/cern.ch/user/l/luarella/work-luarella/public/sf_emu_matching")
parser.add_argument("--brick", dest="brick", type=int, default=21)
parser.add_argument("--run", dest="run", type=int, default=1)
parser.add_argument("--binwidth",dest="binwidth",type=int, default=100)
parser.add_argument("--cellx", dest="cellx", type=int, default=9)
parser.add_argument("--celly", dest="celly", type=int, default=15)
parser.add_argument("--minclusters", dest="min_clusters", type=int, default=1)
parser.add_argument("--threshold", dest="threshold", type=int, default=5) # number of new tracks per bin for clustering
parser.add_argument("--maxgap",    dest="maxgap",    type=int, default=1) # max gap for clustering in xy and z
parser.add_argument("--mc", dest="is_mc", action='store_true')
args = parser.parse_args()

nbins_cell = int(10000/args.binwidth)
xi_cell, xf_cell, yi_cell, yf_cell = get_cell_borders(args.cellx, args.celly, args.brick)

print("Opening FEDRA file")    
fedra_tfile = ROOT.TFile(f"{args.fedra_fname}")
fedra_ttree = fedra_tfile.Get("tracks")
print("Fedra file: ", fedra_tfile)

import shower_clustering as shwclus

shwclus.temp_tree(fedra_ttree, args.temp_output_file)


# input ttree (preselection)
tfile_input = ROOT.TFile(args.temp_output_file)
ttree_input = tfile_input.Get("bin_tree")

# first, per-plate clusters in xy
xy_clus = {}
cell_xyz_clusters = []
print("Will make XY clusters")
for p in range(3,57): # FEDRA tracks cannot start in p=57, so excluded
    print(f"clustering plate {p}")
    #h2_p = histo_tfile.Get(f"cells/c{args.cellx}_{args.celly}/h2_{args.cellx}_{args.celly}_p{p}")
    thres = args.threshold
    #if h2_p.GetEntries() > 20000:
    #    thres+=1
    xy_clus[p] = shwclus.cluster_xy(ttree_input, p, thres,args.maxgap)
print("Will make Z clusters")
for p in range(3,57):
    print(f"Z-clustering up to plate {p}")
    cell_xyz_clusters = shwclus.cluster_z(cell_xyz_clusters, xy_clus[p],args.maxgap)

print("Clusterized  XYZ")
        

#xi, xf, yi, yf = get_cell_borders(args.cellx, args.celly, args.brick)
h3 = ROOT.TH3F("h3",
               f"Cluster showers in cell {args.cellx},{args.celly};z (plate);x (#mum);y (#mum)",
               57, 0, 57,
               nbins_cell, xi_cell, xf_cell,
               nbins_cell, yi_cell, yf_cell
               )

print(f"Printing showers above {args.min_clusters} clusters")
print("Shower\t clusters\t startplate\t endplate\t content\t cluster 0\t\t c0 x,y,z")
d_cluster_sel = {}
n_sum_bins = 0
for i,c in enumerate(cell_xyz_clusters):
    """
    this loop does NOT make the clusters, it only makes a "boxy
    selection"
    """
    myshower = shwclus.cluster_shower(c,args.cellx, args.celly, args.binwidth, run=args.run, brick=args.brick)
    if myshower.get_nclusters() >= args.min_clusters:
        c0 = myshower.get_cluster(0)
        x,y,z = myshower.get_emu_coord(c0)
        print(f"{i}\t {myshower.get_nclusters()}\t\t {myshower.get_start_plate()}\t\t {myshower.get_end_plate()}\t\t {myshower.get_content()}\t\t {c0}\t {x}, {y}, {z}")
        # fill selection string (to be used later)
        cluster_sel = ""
        cluster_sel = myshower.get_fedra_selection(cluster_sel)
        d_cluster_sel = myshower.get_boxy_dict(i,d_cluster_sel)
        n_sum_bins += myshower.get_nclusters()
        for c in range(myshower.get_nclusters()):
            clus = myshower.get_cluster(c)
            x,y,z = myshower.get_emu_coord(clus)
            #h3.Fill(clus[2], clus[0], clus[1], clus[3])
            # fill 3d histo
            h3.Fill(clus[2], x, y, clus[3])
print("now we have the rough selection, we can copy the tree")
print("")

# output ttree
output_filename = f"{args.output_dir}/cluster_{args.cellx}_{args.celly}_bin{args.binwidth}_minclus{args.min_clusters}_thres{args.threshold}_maxgap{args.maxgap}.root"
out_tfile = ROOT.TFile(output_filename,"recreate")
out_ttree = ROOT.TTree("emu_match","Matching tree, from emu fedra")

#
emu_x_ini   = array('f',[0])
emu_x_end   = array('f',[0])
emu_y_ini   = array('f',[0])
emu_y_end   = array('f',[0])
emu_z_ini   = array('i',[0])
emu_z_end   = array('i',[0])
emu_z_max   = array('i',[0])
emu_cell_x  = array('i',[0])
emu_cell_y  = array('i',[0])
emu_binning = array('i',[0])
emu_run   = array('i',[0])
emu_brick   = array('i',[0])
emu_nclusters = array('i',[0])
emu_ntracks = array('f',[0])
emu_emcevt  = ROOT.std.vector('int')()
emu_emcevt_ntracks = ROOT.std.vector('int')()
emu_purity  = array('f',[0])

emu_cell_x[0]  = args.cellx
emu_cell_y[0]  = args.celly
emu_binning[0] = args.binwidth
emu_run[0]     = args.run
emu_brick[0]   = args.brick

clus_x = ROOT.std.vector('float')()
clus_y = ROOT.std.vector('float')()
clus_z = ROOT.std.vector('float')()
clus_ntracks = ROOT.std.vector('float')()
clus_tracks = ROOT.std.vector(ROOT.std.vector('int'))()

out_ttree.Branch("shw_nclusters", emu_nclusters, "emu_nclusters/I")
out_ttree.Branch("shw_ntracks", emu_ntracks, "emu_ntracks/F")
out_ttree.Branch("shw_x_ini", emu_x_ini, "emu_x_ini/F")
out_ttree.Branch("shw_x_end", emu_x_end, "emu_x_end/F")
out_ttree.Branch("shw_y_ini", emu_y_ini, "emu_y_ini/F")
out_ttree.Branch("shw_y_end", emu_y_end, "emu_y_end/F")
out_ttree.Branch("shw_z_ini", emu_z_ini, "emu_z_ini/I")
out_ttree.Branch("shw_z_end", emu_z_end, "emu_z_end/I")
out_ttree.Branch("shw_z_max", emu_z_max, "emu_z_max/I")
out_ttree.Branch("shw_cell_x", emu_cell_x, "emu_cell_x/I")
out_ttree.Branch("shw_cell_y", emu_cell_y, "emu_cell_y/I")
out_ttree.Branch("shw_binning", emu_binning, "emu_binning/I")
out_ttree.Branch("shw_run", emu_run, "emu_run/I")
out_ttree.Branch("shw_brick", emu_brick, "emu_brick/I")
out_ttree.Branch("shw_eMCEvt",emu_emcevt)
out_ttree.Branch("shw_eMCEvt_ntracks",emu_emcevt_ntracks)
out_ttree.Branch("shw_purity",emu_purity, "emu_purity/F")
out_ttree.Branch("clus_x",clus_x)
out_ttree.Branch("clus_y",clus_y)
out_ttree.Branch("clus_z",clus_z)
out_ttree.Branch("clus_ntracks",clus_ntracks)
out_ttree.Branch("clus_tracks",clus_tracks)

for i,c in enumerate(cell_xyz_clusters):

    emu_x_ini[0] = 0.0
    emu_x_end[0] = 0.0
    emu_y_ini[0] = 0.0
    emu_y_end[0] = 0.0
    emu_z_ini[0] = 0
    emu_z_end[0] = 0
    emu_z_max[0] = 0
    emu_nclusters[0] = 0
    emu_ntracks[0] = 0
    emu_emcevt.clear()
    emu_emcevt_ntracks.clear()
    emu_purity[0] = 0.0
    clus_x.clear()
    clus_y.clear()
    clus_z.clear()
    clus_ntracks.clear()
    clus_tracks.clear()
    
    myshower = shwclus.cluster_shower(c,args.cellx, args.celly, args.binwidth, run=args.run, brick=args.brick)
    if myshower.get_nclusters() >= args.min_clusters:
        emu_nclusters[0] = myshower.get_nclusters()
        emu_ntracks[0] = myshower.get_content()
        emu_z_ini[0] = myshower.get_start_plate()
        emu_z_end[0] = myshower.get_end_plate()
        emu_z_max[0] = myshower.get_max_plate()
        emu_x_ini[0], emu_y_ini[0] = myshower.get_xy_center_at_plate(myshower.get_start_plate())
        emu_x_end[0], emu_y_end[0] = myshower.get_xy_center_at_plate(myshower.get_end_plate())
        
        for i in range(myshower.get_nclusters()):
            clus = myshower.get_cluster(i)
            clus_x.push_back(clus[0])
            clus_y.push_back(clus[1])
            clus_z.push_back(clus[2])
            clus_ntracks.push_back(clus[3])
            this_cluster_tracks = ROOT.std.vector('int')()
            for trk in clus[4]:
                this_cluster_tracks.push_back(trk)
            clus_tracks.push_back(this_cluster_tracks)

        if args.is_mc:
            print(f"======================= SHOWER {i} ===========================")
            d_mcevt = {}
            l_trackcounter = 0
            print(f"Copying cluster {i} tree... (~?? minutes). Cluster selection:")
            print(f"TTree copied. Running over sel tree, entrie:s {tree_sel.GetEntries()} / {tree_sel.GetEntries()}")
            for ievent, event in enumerate(tree_sel):
                if myshower.is_xyz_in_cluster(event.sf[0].X(), event.sf[0].Y(), event.s[0].Plate()):
                    l_trackcounter += 1
                    if event.s[0].MCEvt() not in d_mcevt:
                        d_mcevt[event.s[0].MCEvt()] = 1
                    else:
                        d_mcevt[event.s[0].MCEvt()] += 1

            print("mc tracks in shower",l_trackcounter)
            print("\tnbins:",myshower.get_content())
            # sort d_mcevt from high to low value
            d_mcevt_sorted = sorted(d_mcevt.items(), key=lambda item: item[1], reverse=True)
            d_mcevt = dict(d_mcevt_sorted)
            print("mcevt dictionary:",d_mcevt)
            mcevt = max(d_mcevt, key=d_mcevt.get)
            print("event with most tracks:",mcevt)
            purity = d_mcevt[mcevt]/float(l_trackcounter)
            print("Purity",purity)
            emu_purity[0] = purity
            for mcevt in d_mcevt:
                emu_emcevt.push_back(mcevt)
                emu_emcevt_ntracks.push_back(d_mcevt[mcevt])
        out_ttree.Fill()
# finished looping over clusters
# write output root file
print("Finished looping over clusters. Writing output root file")
out_ttree.Write()
    
            
ROOT.gStyle.SetOptStat(0)
c = ROOT.TCanvas()
c.SetCanvasSize(1000,1000)
out_pdf = f"{args.work_dir}/emu/img/clusters_b{args.run:04d}{args.brick}_{args.cellx}_{args.celly}_bin{args.binwidth}_minclus{args.min_clusters}_thres{args.threshold}_maxgap{args.maxgap}.pdf"
c.Print(f"{out_pdf}[")

# 3d
h3.Draw("box2z")
c.Print(f"{out_pdf}")

# xz
c.SetTheta(90.0)
c.SetPhi(0.0)
c.Print(f"{out_pdf}")

# yz
c.SetTheta(0.0)
c.SetPhi(0.0)
c.Print(f"{out_pdf}")

c.Print(f"{out_pdf}]")
