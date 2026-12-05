import customtkinter as ctk

class MoleculeBrowser(ctk.CTkFrame):
    
    def __init__(self, master, molData: list, **kwargs):
        super().__init__(master, **kwargs)

        self.molData = molData
        self.current_index = 0

        # Header 
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=8, pady=(8, 4))

        self.counter_label = ctk.CTkLabel(
            header, text="0 \ 0", font=ctk.CTkFont(size=16, weight="bold")
        )
        self.counter_label.pack(side="left")

        # Navigation 
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=8, pady=4)

        self.prev_btn = ctk.CTkButton(nav, text="<- Prev", width=80, command=self.prev_molecule)
        self.prev_btn.pack(side="left", padx=(0, 6))

        self.next_btn = ctk.CTkButton(nav, text="Next ->", width=80, command=self.next_molecule)
        self.next_btn.pack(side="left")

        #  Search 
        search = ctk.CTkFrame(self, fg_color="transparent")
        search.pack(fill="x", padx=8, pady=4)

        ctk.CTkLabel(search, text="Mol ID:").pack(side="left", padx=(0, 6))
        self.search_entry = ctk.CTkEntry(search, width=100, placeholder_text="e.g. 42")
        self.search_entry.pack(side="left", padx=(0, 6))
        self.search_entry.bind("<Return>", lambda e: self.search_molecule())

        ctk.CTkButton(search, text="Show", width=60, command=self.search_molecule).pack(side="left")

        # Display area 
        self.display = ctk.CTkTextbox(self, height=220, font=ctk.CTkFont(family="Consolas", size=13))
        self.display.pack(fill="both", expand=True, padx=8, pady=8)

        self.refresh()

    # Public methods
    def set_data(self, molData: list):
        """Replace the molecule list and reset view."""
        self.molData = molData
        self.current_index = 0
        self.refresh()

    def refresh(self):
        n = len(self.molData)
        if n == 0:
            self.counter_label.configure(text="0 \ 0")
            self.display.delete("0.0", "end")
            self.display.insert("0.0", "No molecules loaded.")
            self.prev_btn.configure(state="disabled")
            self.next_btn.configure(state="disabled")
            return

        self.current_index = max(0, min(self.current_index, n - 1))
        mol = self.molData[self.current_index]

        self.counter_label.configure(text=f"{self.current_index} \ {n - 1}")
        self.prev_btn.configure(state="normal" if self.current_index > 0 else "disabled")
        self.next_btn.configure(state="normal" if self.current_index < n - 1 else "disabled")

        self._show_molecule(mol)

    def prev_molecule(self):
        if self.current_index > 0:
            self.current_index -= 1
            self.refresh()

    def next_molecule(self):
        if self.current_index < len(self.molData) - 1:
            self.current_index += 1
            self.refresh()

    def search_molecule(self):
        raw = self.search_entry.get().strip()
        if not raw:
            return
        try:
            target_id = int(raw)
        except ValueError:
            self.display.delete("0.0", "end")
            self.display.insert("0.0", "Invalid ID (must be integer).")
            return

        for i, mol in enumerate(self.molData):
            if getattr(mol, "id", None) == target_id:
                self.current_index = i
                self.refresh()
                return

        self.display.delete("0.0", "end")
        self.display.insert("0.0", f"Molecule ID {target_id} not found.")

    # Internal 
    def _show_molecule(self, mol):
        lines = [
            f"ID:              {getattr(mol, 'id', '-')}",
            f"Stability:       {getattr(mol, 'stability', '-'):.3f}",
            f"Formation:       {getattr(mol, 'formation', '-')}",
            f"Parent1 ID:      {getattr(mol, 'parent1_ID', '-')}",
            f"Parent2 ID:      {getattr(mol, 'parent2_ID', '-')}",
            f"True Parent:     {getattr(mol, 'trueParent', '-')}",
            f"Enzyme Parent:   {getattr(mol, 'enzymeParent', '-')}",
            f"Stoichiometry:   {getattr(mol, 'stoichiometry', '-')}",
            f"Reversal Type:   {getattr(mol, 'myReversalType', '-')}",
            f"Code:            {getattr(mol, 'code', '-')}",
        ]
        self.display.delete("0.0", "end")
        self.display.insert("0.0", "\n".join(lines))