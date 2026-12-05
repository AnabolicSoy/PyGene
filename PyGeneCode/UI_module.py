
# Ui startup display
# Ui popups for settings


import customtkinter as ctk
import os 

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import Simulation_module as simMod
import numpy as np
import MoleculeBrowser as mb


baseAdress = os.getcwd()

ctk.set_appearance_mode("dark")
ctk.set_default_color_theme("dark-blue")

#
# Reusable plot panel
# 

class BasePlotPanel(ctk.CTkFrame):
    def __init__(self, master, title="", figsize=(4, 3), **kwargs):
        super().__init__(master, **kwargs)

        self.title_label = ctk.CTkLabel(self, text=title, font=ctk.CTkFont(size=13, weight="bold"))
        self.title_label.pack(pady=(4, 2))

        self.fig = Figure(figsize=figsize, dpi=100, facecolor="#2b2b2b")
        self.ax = self.fig.add_subplot(111)
        self.ax.set_facecolor("#1e1e1e")
        self.ax.tick_params(colors="white", labelsize=8)
        for spine in self.ax.spines.values():
            spine.set_color("#555555")

        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True, padx=4, pady=4)

# 1. Normal positive bar / histogram
class BarPlotPanel(BasePlotPanel):
    def __init__(self, master, title="", color="#e74c3c", **kwargs):
        super().__init__(master, title=title, **kwargs)
        self.color = color

        x = np.arange(10)
        heights = np.random.randint(1, 20, size=10)

        # empty placeholder
        self.ax.bar(x, heights, color=self.color)
        self.canvas.draw()

    def update(self,data):
        x = np.arrange(len(data))
        self.ax.bar(x,data,color = self.color)
        self.canvas.draw()

# 2. Centered bar (negative + positive, 0 in the middle)
class CenteredBarPlotPanel(BasePlotPanel):
    def __init__(self, master, title="", **kwargs):
        super().__init__(master, title=title, **kwargs)
        self.ax.axhline(0, color="white", linewidth=0.8)  # zero line

        x = np.arange(10)
        heights = np.random.randint(-20, 20, size=10)

        self.ax.bar(x, heights, color="#2ecc71")
        self.canvas.draw()

    def update(self,data):
        x = np.arrange(len(data))
        self.ax.bar(x,data,color = self.color)
        self.canvas.draw()

# 3. imshow-style (Gene / Promoter Expression Maps)
class ImshowPanel(BasePlotPanel):
    def __init__(self, master, title="", **kwargs):
        super().__init__(master, title=title, figsize=(4, 4), **kwargs)
        # empty placeholder image

        

        data = np.zeros((2 ,80 ))

        for x in range(data.shape[0]):
           for y in range(data.shape[1]):
             data[x,y] = -10 +  np.random.random() * 20

        self.im = self.ax.imshow(data, cmap="viridis", aspect="auto")
        self.ax.set_xticks([])
        self.ax.set_yticks([])
        self.canvas.draw()

    def update(self,gene_promoter_activation_array, isTwoRow : bool):
        
        if isTwoRow:
        
           data = np.zeros((2,len(gene_promoter_activation_array)))

           for x in range( len(gene_promoter_activation_array) ):
               data[0,x] = gene_promoter_activation_array[0][x]
               data[1,x] = gene_promoter_activation_array[1][x]

        else:
        
            data = np.array(gene_promoter_activation_array)

        self.im = self.ax.imshow( data , cmap="viridis", aspect="auto")
        self.canvas.draw()

# 
# Data table panel (right side)
# 
class DataTablePanel(ctk.CTkFrame):
    def __init__(self, master, **kwargs):
        super().__init__(master, **kwargs)

        header = ctk.CTkLabel(self, text="Molecule Database", font=ctk.CTkFont(size=14, weight="bold"))
        header.pack(pady=(6, 4))

        self.molCount = 30

        self.data = [] # [headers][mol range]

        for x in range(3):
            self.data.append([])
            for y in range(self.molCount):
                self.data[-1].append(round(np.random.random()*10))

        self.data.append([])
        for y in range(self.molCount):
            ar = []
            for x in range( round(np.random.random()*8) + 4):
                ar.append(round(np.random.random()*4))
            self.data[-1].append(ar)

        lblArray  = [] # [headers][mol range]

        # simple scrollable placeholder table
        self.table_frame = ctk.CTkScrollableFrame(self)
        self.table_frame.pack(fill="both", expand=True, padx=6, pady=6)

        # header row
        headers = ["Mol ID", "len", "count", "code"]

        
        lbl = ctk.CTkLabel(self.table_frame, text="Mol ID", font=ctk.CTkFont(weight="bold"))
        lbl.grid(row=0, column=0, padx=3, pady=1, sticky="w")
        
        lbl = ctk.CTkLabel(self.table_frame, text="len", font=ctk.CTkFont(weight="bold"))
        lbl.grid(row=0, column=1, padx=3, pady=1, sticky="w")
        
        lbl = ctk.CTkLabel(self.table_frame, text="count", font=ctk.CTkFont(weight="bold"))
        lbl.grid(row=0, column=2, padx=3, pady=1, sticky="w")
        
        lbl = ctk.CTkLabel(self.table_frame, text="code", font=ctk.CTkFont(weight="bold"))
        lbl.grid(row=0, column=3, padx=4, pady=1, sticky="w")

        # empty rows for now
        for c in range(4):

            for r in range(1,self.molCount+1):

                lblArray.append(ctk.CTkLabel(self.table_frame, text= str(self.data[c][r-1]) ))
                lblArray[-1].grid(row=r, column=c, padx=1, pady=1, sticky="w")

# 
# Main Application
# 
class OrganismDisplay(ctk.CTk):



    def __init__(self,metaData,molCountData , array_4loop, array_3loop, array_2loop, data_splicing , data_binding,molData_):
        super().__init__()

        
        self.metaData = metaData
        self.molCountData = molCountData
        self.array_4loop = array_4loop
        self.array_3loop = array_3loop
        self.array_2loop = array_2loop
        self.data_splicing = data_splicing
        self.data_binding = data_binding

        # setup main vars

        self.title("Organism Simulation Display")
        self.geometry("1400x900")
        self.minsize(1100, 700)

        self.tabview = ctk.CTkTabview(self)
        self.tabview.pack(padx=15, pady=15, fill="both", expand=True)
        
        self.tab_startup1 = self.tabview.add("Organism Base Data")
        self.tab_startup2 = self.tabview.add("Organism Status")
        self.tab_startup3 = self.tabview.add("Molecule Browser")

        self.MoleculeBrowserFrame = mb.MoleculeBrowser( master = self.tab_startup3 , molData = molData_)

        self.build_startup_tab( self.tab_startup1,self.metaData,self.molCountData , self.array_4loop, self.array_3loop, self.array_2loop, self.data_splicing , self.data_binding)

        # Base data

        # Main Upper Lower Frame

        self.main_frame = ctk.CTkFrame(self.tab_startup2, fg_color="transparent")
        self.main_frame.pack(fill="both", expand=True)

        # configure grid weights

        self.main_frame.grid_rowconfigure      (0, weight=1)
        self.main_frame.grid_rowconfigure      (1, weight=1, minsize = 250)
        self.main_frame.grid_rowconfigure      (2, weight=0, minsize = 200)

        self.main_frame.grid_columnconfigure   (0, weight=1)
        self.main_frame.grid_columnconfigure   (1, weight=1, minsize = 400)

        #  upper LEFT upper : 1×4 plot grid 

        self.left_upper_frame = ctk.CTkFrame(self.main_frame)
        self.left_upper_frame.grid(row=0, column=0, sticky="nsew", padx= 2 , pady= 2)

        self.left_upper_frame.grid_columnconfigure ( (0,1,2,3) , weight=1 )
        self.left_upper_frame .grid_rowconfigure( 0 , weight=1)

        #  upper LEFT Lower : 3×1 plot grid 

        self.right_lower_frame = ctk.CTkFrame(self.main_frame, height = 10)
        self.right_lower_frame .grid(row=1, column=0, sticky="nsew", padx= 2 , pady= 2)
        self.right_lower_frame.grid_propagate(False) 
        self.right_lower_frame .grid_rowconfigure((0, 1 , 2), weight=1)
        self.right_lower_frame .grid_columnconfigure( 0 , weight=1)

        # ----------------------------------------------------------------------------------- #

        self.plot_qnt    = BarPlotPanel(self.left_upper_frame, title="Molecule Abs Qnt Array")
        self.plot_qnt.grid(row=0, column=0, sticky="nsew", padx=3, pady=3)

        self.plot_delta  = CenteredBarPlotPanel(self.left_upper_frame, title="Molecule Abs Delta")
        self.plot_delta.grid(row=0, column=1, sticky="nsew", padx=3, pady=3)

        self.plot_decay  = BarPlotPanel(self.left_upper_frame, title="Molecule Abs Decay Array")
        self.plot_decay.grid(row=0, column=2, sticky="nsew", padx=3, pady=3)

        self.plot_gene   = BarPlotPanel(self.left_upper_frame, title="Gene Expression Map")
        self.plot_gene.grid(row=0, column=3, sticky="nsew", padx=3, pady=3)

        # ----------------------------------------------------------------------------------- #

        self.gene_map = ImshowPanel(self.right_lower_frame, title="Gene Expression Map ")
        self.gene_map.grid(row=0, column=0, sticky="nsew", padx=1, pady=1)

        self.promoter_map = ImshowPanel(self.right_lower_frame, title="Promoter Expression Map ")
        self.promoter_map.grid(row=1, column=0, sticky="nsew", padx=1, pady=1)

        self.promoter_map = ImshowPanel(self.right_lower_frame, title="Genome Expression Map ")
        self.promoter_map.grid(row=2, column=0, sticky="nsew", padx=1, pady=1)

        # ----------------------------------------------------------------------------------- #

        self.table_panel = DataTablePanel(self.main_frame)
        self.table_panel.grid(row=0,rowspan = 2, column=1, sticky="nsew", padx=2, pady=2)

        # ----------------------------------------------------------------------------------- #

        self.bottom_frame = ctk.CTkFrame(self.main_frame,height = 80)
        self.bottom_frame.grid(row=2, column=0, columnspan = 2, sticky="nsew", padx=2, pady=2)

        self.startUpSimEnv_btn = ctk.CTkButton(self.bottom_frame, width = 150, height = 20, command = simMod.startUpSimEnv , text = "Create Sim Env")
        self.startUpSimEnv_btn.place(x = 50,y = 50)
    
        # ----------------------------------------------------------------------------------- #

        ctk.CTkLabel(self.bottom_frame,text="Other UI stuff (keep empty)",font=ctk.CTkFont(size=14)).pack(expand=True)

    def build_startup_tab(self, parent,metaData,molCountData , array_4loop, array_3loop, array_2loop, data_splicing , data_binding):
            
            #  metaData       : ( organism ID (int) - Generation (int) - Branch (str) )
            #  molCountData   : ( simPoolCount (int) , BaseMols (int) , Order1Mols (int) , Order2Mols (int) , Order3Mols (int) , Order4Mols (int) 
            #                     codedBaseMols (int) , codedOrder1Mols (int) , codedOrder2Mols (int) , codedOrder3Mols (int) , codedOrder4Mols (int) ) 
            #  array_4loop        [n],[m],[j],[i] , [n1],[m1],[j1],[i1] , [n2],[m2],[j2],[i2],...  :
            #   
            #                     [n] : [ molID_A  , molID_B  , molID_C  , molID_D  ] , [int]
            #                     [m] : [ molID_Na , molID_Nb , molID_Nc , molID_Nd ] , [int]
            #                     [j] : [ prm_A    , prm_B    , prm_C    , prm_D    ] , [str]
            #                     [i] : [ gene_A   , gene_B   , gene_C   , gene_D   ]   [str] 
            #                   
            #  array_3loop        [n],[m],[j],[i] , [n1],[m1],[j1],[i1] , [n2],[m2],[j2],[i2],...  :
            #   
            #                     [n] : [ molID_A  , molID_B  , molID_C   ] , [int]
            #                     [m] : [ molID_Na , molID_Nb , molID_Nc  ] , [int]
            #                     [j] : [ prm_A    , prm_B    , prm_C     ] , [str]
            #                     [i] : [ gene_A   , gene_B   , gene_C    ]   [str] 
            #                   
            #  array_2loop        [n],[m],[j],[i] , [n1],[m1],[j1],[i1] , [n2],[m2],[j2],[i2],...  :
            #   
            #                     [n] : [ molID_A  , molID_B    ] , [int]
            #                     [m] : [ molID_Na , molID_Nb   ] , [int]
            #                     [j] : [ prm_A    , prm_B      ] , [str]
            #                     [i] : [ gene_A   , gene_B     ]   [str] 
            #                   
            #  data_splicing  : int
            #  data_binding   : int

            # Main container
            main_frame = ctk.CTkFrame(parent, fg_color="green")
            main_frame.pack(fill="both", expand=True, padx=5, pady=5)

            # ========== LEFT SECTION (molecule counts) ==========
            left_frame = ctk.CTkFrame(main_frame, corner_radius=10)
            left_frame.pack(side="left", fill="y", padx=5, pady=5)

            # Title for left section
            ctk.CTkLabel(left_frame, text="Molecule Counts", font=ctk.CTkFont(size=13, weight="bold")).pack(pady=(8, 6))

            def make_mol_row(parent, text, value="0"):

                row = ctk.CTkFrame(parent, fg_color="transparent")
                row.pack(fill="x", padx=8, pady=3)

                lbl = ctk.CTkLabel(row, text=text, width=110, anchor="w", font=ctk.CTkFont(size=12))
                lbl.pack(side="left")

                badge = ctk.CTkLabel(row, text="int", width=32, height=22,
                                        fg_color="#2E7D32", corner_radius=5,
                                        font=ctk.CTkFont(size=11, weight="bold"))
                badge.pack(side="left", padx=4)

                val = ctk.CTkLabel(row, text=value, width=50, anchor="e",
                                    font=ctk.CTkFont(size=12))
                val.pack(side="left", padx=(4, 0))

                return val  # helper func

            # Left column of molecule types
            self.sim_pool_count = make_mol_row( left_frame , "SimPool Count", str(molCountData[0] ))
            self.base_mols      = make_mol_row( left_frame , "Base mols"    , str(molCountData[1] ))
            self.order1_mols    = make_mol_row( left_frame , "Order 1 mols" , str(molCountData[2] ))
            self.order2_mols    = make_mol_row( left_frame , "Order 2 mols" , str(molCountData[3] ))
            self.order3_mols    = make_mol_row( left_frame , "Order 3 mols" , str(molCountData[4] ))
            self.order4_mols    = make_mol_row( left_frame , "Order 4 mols" , str(molCountData[5] ))

            # Spacer
            ctk.CTkLabel(left_frame, text="").pack(pady=4)

            # Coded versions
            self.coded_base   = make_mol_row( left_frame , "coded base mols"    , str(molCountData[6]  ))
            self.coded_order1 = make_mol_row( left_frame , "coded order 1 mols" , str(molCountData[7]  ))
            self.coded_order2 = make_mol_row( left_frame , "coded order 2 mols" , str(molCountData[8]  ))
            self.coded_order3 = make_mol_row( left_frame , "coded order 3 mols" , str(molCountData[9]  ))
            self.coded_order4 = make_mol_row( left_frame , "coded order 4 mols" , str(molCountData[10] ))

            # ========== MIDDLE SECTION (Loop / action buttons) ==========

            mid_frame = ctk.CTkFrame(main_frame, corner_radius=10, width=140)
            mid_frame.pack(side="left", fill="y", padx=4, pady=4)
            mid_frame.pack_propagate(False)

            ctk.CTkLabel(mid_frame, text="Actions", font=ctk.CTkFont(size=13, weight="bold")).pack(pady=(10, 8))

            btn_style = {
                "width": 110,
                "height": 36,
                "corner_radius": 8,
                "font": ctk.CTkFont(size=13, weight="bold"),
                "fg_color": "#2E7D32",
                "hover_color": "#1B5E20"
            }

            self.btn_4loop = ctk.CTkButton(mid_frame, text="4Loop", command=lambda: self.setupLoopDisplay(4), **btn_style)
            self.btn_4loop.pack(pady=5)

            self.btn_3loop = ctk.CTkButton(mid_frame, text="3Loop", command=lambda: self.setupLoopDisplay(3), **btn_style)
            self.btn_3loop.pack(pady=5)

            self.btn_2loop = ctk.CTkButton(mid_frame, text="2Loop", command=lambda: self.setupLoopDisplay(2), **btn_style)
            self.btn_2loop.pack(pady=5)

            self.btn_splicing = ctk.CTkLabel(mid_frame, text="splicing : " + str(data_splicing), width=110, height = 36,font=ctk.CTkFont(size=12))
            self.btn_splicing.pack(pady=5)

            self.btn_binding = ctk.CTkLabel(mid_frame, text="binding : " + str(data_binding), width=110, height = 36,font=ctk.CTkFont(size=12))
            self.btn_binding.pack(pady=5)

            # Organism ID / Generation / Branch
            id_frame = ctk.CTkFrame(mid_frame, fg_color="#1A1A1A", corner_radius=6)
            id_frame.pack(side="bottom", fill="x", padx=8, pady=12)
            ctk.CTkLabel(id_frame, text="Organism ID - Generation - Branch",
                            font=ctk.CTkFont(size=11), wraplength=110).pack(padx=6, pady=8)


            # ========== RIGHT SECTION (Loop Display) ==========


            right_frame = ctk.CTkFrame(main_frame, corner_radius=10)
            right_frame.pack(side="left", fill="both", expand=True, padx= 5 , pady=5)


            # Header with < > buttons and title
            header = ctk.CTkFrame(right_frame, fg_color="transparent")
            header.pack(fill="x", padx=10, pady=(10, 5))


            self.btn_prev = ctk.CTkButton(header, text="<", width=36, height=28,
                                            command=self.prev_loop,
                                            fg_color="#2E7D32", hover_color="#1B5E20")
            self.btn_prev.pack(side="left")


            ctk.CTkLabel(header, text="Loop Display", font=ctk.CTkFont(size=14, weight="bold")).pack(side="left", expand=True)

            self.btn_next = ctk.CTkButton(header, text=">", width=36, height=28,
                                            command=self.next_loop,
                                            fg_color="#2E7D32", hover_color="#1B5E20")
            self.btn_next.pack(side="right")

            # Current loop index display
            self.loop_index_label = ctk.CTkLabel(right_frame, text="0",
                                                    font=ctk.CTkFont(size=16, weight="bold"),
                                                    width=60, height=28,
                                                    fg_color="#1A1A1A", corner_radius=6)
            self.loop_index_label.pack(pady=6)

            #  =================================================================  #
            #  AUTO CATALYTIC NETWORK VIEW
            #  =================================================================  #

            cycle_frame = ctk.CTkFrame(right_frame, fg_color="transparent")
            cycle_frame.pack(pady=10)

            # Create the four nodes

            node_style = {"width": 50, "height": 50, "corner_radius": 8,
                            "fg_color": "#2E7D32"}

            # Using a grid for the cycle

            self.node_A = ctk.CTkFrame(cycle_frame, **node_style)
            self.node_B = ctk.CTkFrame(cycle_frame, **node_style)
            self.node_C = ctk.CTkFrame(cycle_frame, **node_style)
            self.node_D = ctk.CTkFrame(cycle_frame, **node_style)

            self.node_A.grid(row=0, column=0, padx=15, pady=8)
            self.node_B.grid(row=0, column=1, padx=15, pady=8)
            self.node_D.grid(row=1, column=0, padx=15, pady=8)
            self.node_C.grid(row=1, column=1, padx=15, pady=8)

            self.node_A_label = ctk.CTkLabel(self.node_A, text="A",  font = ctk.CTkFont(size=14, weight="bold") )
            self.node_B_label = ctk.CTkLabel(self.node_B, text="B",  font = ctk.CTkFont(size=14, weight="bold") )
            self.node_C_label = ctk.CTkLabel(self.node_C, text="C",  font = ctk.CTkFont(size=14, weight="bold") )
            self.node_D_label = ctk.CTkLabel(self.node_D, text="D",  font = ctk.CTkFont(size=14, weight="bold") )
             
            self.nodeSubLables = []

            for r, c, node in [(0, 0, "A"), (0, 1, "B"), (1, 1, "C"), (1, 0, "D")]:
                
                self.nodeMainLables.append( ctk.CTkLabel(cycle_frame, text="n", width=22, height=20,
                                        fg_color="#1B5E20", corner_radius=4,
                                        font=ctk.CTkFont(size=10, weight="bold")) )
                
                if node in ("A", "B"):
                    self.nodeMainLables[-1].grid( row=r, column=c, sticky="ne", padx=(35, 0), pady=(0, 25) )
                else:
                    self.nodeMainLables[-1].grid( row=r, column=c, sticky="se", padx=(35, 0), pady=(25, 0) )

            # Promoter / Gene tables
            table_frame = ctk.CTkFrame(right_frame, fg_color="transparent")
            table_frame.pack(fill="x", padx=12, pady=(5, 12))

            headers = [" Substrate ", " Promotor ", " Gene ", " CoEnzyme ", " Promotor ", " Gene "]

            for i, h in enumerate(headers):
                ctk.CTkLabel(table_frame, text=h, font=ctk.CTkFont(size=11, weight="bold"),
                                width=55).grid(row=0, column=i, padx=2, pady=2)

            self.node_dataTableArray = [] # ([data@1] , [data@2] , [data@3] , [data@4] )
            # [ data@1 ] 
            # : [ refLabel_Substrate_Prm , refLabel_Substrate_Gene , refLabel_CoEnzyme_Prm , refLabel_CoEnzyme_Gene ]

            for idx, letter in enumerate(["1: ", "2: ", "3: ", "4: "]):
            
                self.node_dataTableArray.append([])

                # substrate

                ctk.CTkLabel(table_frame, text=letter, width=30,
                                font=ctk.CTkFont(size=12, weight="bold"),
                                fg_color="#2E7D32", corner_radius=4).grid(row=idx+1, column=0, padx=2, pady=2) 

                # Left prm / Gene
                self.node_dataTableArray[-1].append(  
                    ctk.CTkLabel(table_frame, text="...", width=55, fg_color="#1A1A1A",
                                corner_radius=4).grid(row=idx+1, column=1, padx=2, pady=2)
                )

                self.node_dataTableArray[-1].append(   
                    ctk.CTkLabel(table_frame, text="...", width=55, fg_color="#1A1A1A",
                                corner_radius=4).grid(row=idx+1, column=2, padx=2, pady=2)
                )

                # co enzyme

                ctk.CTkLabel(table_frame, text=letter, width=25, height=22,
                                fg_color="#1B5E20", corner_radius=4,
                                font=ctk.CTkFont(size=10, weight="bold")).grid(row=idx+1, column=3, padx=4, pady=2)
                
                # Right prm / Gene
                
                self.node_dataTableArray[-1].append(          
                ctk.CTkLabel(table_frame, text="...", width=55, fg_color="#1A1A1A",
                                corner_radius=4).grid(row=idx+1, column=4, padx=2, pady=2)
                )

                self.node_dataTableArray[-1].append(          
                ctk.CTkLabel(table_frame, text="...", width=55, fg_color="#1A1A1A",
                                corner_radius=4).grid(row=idx+1, column=5, padx=2, pady=2)
                )

            #  =================================================================  #

            #  VARAIBLES 
            
            #  =================================================================  #
            
            
            self.current_index = 0
            self.maxLoopSize = 0
            self.selectedLoopType = 4


        # ========== Callbacks (placeholders) ==========

    def setupLoopDisplay(self, loop):
                
        print(f"setup loop display : {loop}")

        if loop == 4:

            self.maxLoopSize = len(self.array_4loop)

            self.selectedLoopType = 4

            self.node_A.configure(state="enabled")
            self.node_B.configure(state="enabled")
            self.node_C.configure(state="enabled")
            self.node_D.configure(state="enabled")

            self.current_index = 1
            self.prev_loop(self)


        elif loop == 3:

            self.maxLoopSize = len(self.array_3loop)

            self.selectedLoopType = 3

            self.node_A.configure(state="enabled")
            self.node_B.configure(state="enabled")
            self.node_C.configure(state="enabled")
            self.node_D.configure(state="disabled")

            self.current_index = 1
            self.prev_loop(self)

            
        elif loop == 2:

            self.maxLoopSize = len(self.array_2loop)

            self.selectedLoopType = 2

            self.node_A.configure(state="enabled")
            self.node_B.configure(state="enabled")
            self.node_C.configure(state="disabled")
            self.node_D.configure(state="disabled")
            
            
            self.current_index = 1
            self.prev_loop(self)

        else:

            print(" ERROR IN : setupLoopDisplay ")

    def prev_loop(self):

        self.current_index = min(0, self.current_index - 1)
        
        self.loop_index_label.configure(text=str(self.current_index))

        if self.selectedLoopType == 4: 
            
            self.node_A_label.configure(text = str( self.array_4loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_4loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = str( self.array_4loop[self.current_index * 6]    [2] ))
            self.node_D_label.configure(text = str( self.array_4loop[self.current_index * 6]    [3] ))
            
            self.nodeSubLables[0].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [2] ))
            self.nodeSubLables[3].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [3] ))

            for index in range(4):
                self.node_dataTableArray[index][0].configure( text = str( self.array_4loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_4loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_4loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_4loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme
                 
        elif self.selectedLoopType == 3:

            self.node_A_label.configure(text = str( self.array_3loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_3loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = str( self.array_3loop[self.current_index * 6]    [2] ))
            self.node_D_label.configure(text = "" )
            
            self.nodeSubLables[0].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [2] ))
            self.nodeSubLables[3].configure(text = "" )

            for index in range(3):
                self.node_dataTableArray[index][0].configure( text = str( self.array_3loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_3loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_3loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_3loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme

        elif self.selectedLoopType == 2:

            self.node_A_label.configure(text = str( self.array_2loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_2loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = "" )
            self.node_D_label.configure(text = "" )
            
            self.nodeSubLables[0].configure(text = str( self.array_2loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_2loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = "" )
            self.nodeSubLables[3].configure(text = "" )

            for index in range(2):
                self.node_dataTableArray[index][0].configure( text = str( self.array_2loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_2loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_2loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_2loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme

        print(f"Previous loop > {self.current_index}")

    def next_loop(self):

        self.current_index = max(self.maxLoopSize,self.current_index + 1)

        self.loop_index_label.configure(text=str(self.current_index))

        if self.selectedLoopType == 4: 
            
            self.node_A_label.configure(text = str( self.array_4loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_4loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = str( self.array_4loop[self.current_index * 6]    [2] ))
            self.node_D_label.configure(text = str( self.array_4loop[self.current_index * 6]    [3] ))
            
            self.nodeSubLables[0].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [2] ))
            self.nodeSubLables[3].configure(text = str( self.array_4loop[ (self.current_index * 6) + 1 ]    [3] ))

            for index in range(4):
                self.node_dataTableArray[index][0].configure( text = str( self.array_4loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_4loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_4loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_4loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme
                 
        elif self.selectedLoopType == 3:

            self.node_A_label.configure(text = str( self.array_3loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_3loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = str( self.array_3loop[self.current_index * 6]    [2] ))
            self.node_D_label.configure(text = "" )
            
            self.nodeSubLables[0].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = str( self.array_3loop[ (self.current_index * 6) + 1 ]    [2] ))
            self.nodeSubLables[3].configure(text = "" )

            for index in range(3):
                self.node_dataTableArray[index][0].configure( text = str( self.array_3loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_3loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_3loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_3loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme

        elif self.selectedLoopType == 2:

            self.node_A_label.configure(text = str( self.array_2loop[self.current_index * 6]    [0] ))
            self.node_B_label.configure(text = str( self.array_2loop[self.current_index * 6]    [1] ))
            self.node_C_label.configure(text = "" )
            self.node_D_label.configure(text = "" )
            
            self.nodeSubLables[0].configure(text = str( self.array_2loop[ (self.current_index * 6) + 1 ]    [0] ))
            self.nodeSubLables[1].configure(text = str( self.array_2loop[ (self.current_index * 6) + 1 ]    [1] ))
            self.nodeSubLables[2].configure(text = "" )
            self.nodeSubLables[3].configure(text = "" )

            for index in range(2):
                self.node_dataTableArray[index][0].configure( text = str( self.array_2loop[ (self.current_index * 6) + 2 ][index] ) ) # promotor of the Substrate
                self.node_dataTableArray[index][1].configure( text = str( self.array_2loop[ (self.current_index * 6) + 3 ][index] ) ) # Gene of the Substrate

                self.node_dataTableArray[index][2].configure( text = str( self.array_2loop[ (self.current_index * 6) + 4 ][index] ) ) # promotor of the CoEnzyme
                self.node_dataTableArray[index][3].configure( text = str( self.array_2loop[ (self.current_index * 6) + 5 ][index] ) ) # Gene of the CoEnzyme

        print(f"Next loop > {self.current_index}")


        # Highlight logic can be added here

#================================== DOG SHIT ==========================================#

#class sliderFrame:
#    def __init__(self,root,xPos,yPos,name,sliderMin,sliderMax,intervals):

#        self.label_A0 = ctk.CTkLabel(root,width = 100 , height = 20, text = "---")
#        self.label_A0.place(x = xPos + 150,y = yPos + 20)
    
#        self.label_A1 = ctk.CTkLabel(root,width = 100 , height = 20, text = name)
#        self.label_A1.place(x = xPos + 150,y = yPos - 20 )

#        def sliderUpdate(value):
#                self.label_A0.configure(text = value) 
#                self.label_A0.update()

#        self.slider = ctk.CTkSlider(root,width = 400 , height = 20 ,from_ = sliderMin , to = sliderMax , number_of_steps = intervals,command = sliderUpdate)
#        self.slider.place(x = xPos,y = yPos )

#def CreateUI( functionArray , createSubAtomicParticle, createMacroMols, computeInteractions):

#    root = ctk.CTk()

#    root.title("PyGene")
#    root.geometry("1440x720") 

#    #frame1 = sliderFrame(root,200,100,"stabilityToKineticsConversionFactor" ,2  ,6,20)
#    #frame2 = sliderFrame(root,200,170,"chargeToMassConstant"                ,0.5,2,20)

#    #frame3 = sliderFrame(root,200,240,"microMoldDecompThreshold"            ,1.5,2,20)
#    #frame4 = sliderFrame(root,200,310,"elementDecompThreshold"              ,2  ,6,20)
    
#    #frame5 = sliderFrame(root,600,100,"massPerSubAtomicParticle"            ,1  ,3,20)
#    #frame6 = sliderFrame(root,600,170,"fieldMassTreshold"                   ,2  ,9,20)
    
#    #frame7 = sliderFrame(root,600,240,"bindingEnergyDifferenceTreshold"     ,0.1,5.1,50)

#    #optionsArray30 = [ str(i) for i in range(1, 31)]
#    #optionsArray10 = [ str(i) for i in range(1, 11)]

#    #btn_CreateSubAtomicParticles = ctk.CTkButton(root, width = 150, height = 20, command = createSubAtomicParticle, text = "Create Periodic Table")
#    #btn_CreateSubAtomicParticles.place(x = 50,y = 50)
    
#    #dropDown1 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown1.place(x = 220 ,y = 50)

#    #btn_createMacroMols = ctk.CTkButton(root, width = 100, height = 20, command = createMacroMols)
#    #btn_createMacroMols.place(x = 50,y = 100)
    
#    #dropDown2 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown2.place(x = 150,y = 100)

#    #dropDown3 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown3.place(x = 250,y = 100)
    
#    #dropDown4 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown4.place(x = 350,y = 100)

#    #dropDown5 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown5.place(x = 450,y = 100)

#    #dropDown6 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray30)
#    #dropDown6.place(x = 550,y = 100)

#    #dropDown7 = ctk.CTkOptionMenu(root, width = 100, height = 20,values = optionsArray10)
#    #dropDown7.place(x = 650,y = 100)

#    #btn_computeInteractions = ctk.CTkButton(root, width = 100, height = 20, command = computeInteractions)
#    #btn_computeInteractions.place(x = 50,y = 150)

#    left_panel = ctk.CTkFrame(root)
#    left_panel.pack(side="left", fill="both", expand=True, padx=15, pady=15) 

#    left_panel = ctk.CTkFrame(root)
#    left_panel.pack(side="left", fill="both", expand=True, padx=15, pady=15) 

#    #right_panel = ctk.CTkFrame(root)
#    #right_panel .pack(side="left", fill="both", expand=True, padx=5, pady=5)

#    hist_panel = matplotData(left_panel)
#    hist_panel.pack(fill="y", expand=True, padx=0, pady=0) 

#    hist_panel = matplotData(left_panel)
#    hist_panel.pack(fill="y", expand=True, padx=0, pady=0) 

#    retVars = []

#    return root,retVars
