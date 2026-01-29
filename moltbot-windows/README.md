# MolTBot - AI-Powered Molecular Analysis & Drug Discovery Assistant

<p align="center">
  <img src="resources/icons/icon.png" alt="MolTBot Logo" width="128">
</p>

MolTBot is a Windows desktop application for AI-powered molecular analysis and drug discovery. It's part of the THORL (TGET-HGET-OGET-RGET-LGET) platform for AI-driven drug discovery.

## Features

### 🧪 Molecular Structure Module
- SMILES/SMARTS input and parsing
- Interactive 2D/3D molecular visualization
- Format conversion (SMILES ↔ SDF ↔ MOL2 ↔ PDB)
- Substructure search and highlighting

### 📊 Property Prediction
- **Physicochemical Properties**: MW, LogP, TPSA, HBD, HBA, Rotatable Bonds
- **Drug-likeness Assessment**: Lipinski, Veber, Ghose, Egan, Muegge rules
- **QED Score**: Quantitative Estimate of Drug-likeness
- **Synthetic Accessibility**: Ease of synthesis score

### 💊 ADMET Prediction
- **Absorption**: Caco-2, HIA, P-gp substrate/inhibitor
- **Distribution**: BBB, PPB, VDss, CNS penetration
- **Metabolism**: CYP450 enzyme interactions
- **Excretion**: Clearance, Half-life
- **Toxicity**: hERG, AMES, Hepatotoxicity, LD50

### 🎯 Target Interaction (DTI/DTA)
- Drug-Target Interaction prediction
- Binding affinity estimation
- Target identification from compound structure
- UniProt/ChEMBL target information

### 🧬 Peptide Analysis
- Sequence property calculation (MW, pI, charge, GRAVY)
- Cell-Penetrating Peptide (CPP) prediction
- Instability index and aromaticity
- 3D structure prediction (ESMFold integration)

### 🤖 AI Assistant (LGET)
- Natural language molecular queries
- Context-aware analysis
- Literature-backed recommendations
- Claude API integration

### 🔍 Database Search
- Local compound library management
- PubChem, ChEMBL integration
- Similarity search (Tanimoto)
- Batch processing capabilities

## Installation

### Prerequisites
- Node.js 18+
- Python 3.10+
- Git

### Development Setup

1. **Clone the repository**
```bash
git clone https://github.com/thorl-platform/moltbot.git
cd moltbot/moltbot-windows
```

2. **Install Node.js dependencies**
```bash
npm install
```

3. **Install Python dependencies**
```bash
cd backend
pip install -r requirements.txt
cd ..
```

4. **Start development servers**
```bash
# Terminal 1: Start backend
npm run backend:dev

# Terminal 2: Start frontend
npm run dev

# Terminal 3: Start Electron
npm run electron:dev
```

### Building for Production

```bash
# Build all
npm run build

# Package for Windows
npm run package:win
```

The installer will be created in the `release` directory.

## Project Structure

```
moltbot-windows/
├── src/
│   ├── main/                 # Electron main process
│   │   ├── index.ts         # Main entry point
│   │   ├── preload.ts       # Preload script
│   │   ├── menu.ts          # Application menu
│   │   └── ipc-handlers.ts  # IPC communication
│   ├── renderer/            # React frontend
│   │   ├── components/      # UI components
│   │   ├── hooks/           # Custom React hooks
│   │   ├── services/        # API services
│   │   ├── store/           # Zustand store
│   │   └── styles/          # CSS styles
│   └── shared/              # Shared types & constants
├── backend/                 # Python FastAPI backend
│   ├── app/
│   │   ├── api/routes/      # API endpoints
│   │   ├── services/        # Business logic
│   │   └── models/          # Data models
│   ├── requirements.txt
│   └── main.py
├── resources/               # App resources
│   ├── icons/
│   └── databases/
└── package.json
```

## API Endpoints

### Molecule Operations
- `POST /api/molecule/convert` - Format conversion
- `POST /api/molecule/image2d` - 2D structure image
- `POST /api/molecule/structure3d` - 3D coordinates

### Predictions
- `POST /api/predict/properties` - Physicochemical properties
- `POST /api/predict/admet` - ADMET predictions
- `POST /api/predict/druglikeness` - Drug-likeness scores
- `POST /api/predict/dti` - Drug-target interactions
- `POST /api/predict/dta` - Binding affinity

### Peptide Analysis
- `POST /api/peptide/analyze` - Sequence properties
- `POST /api/peptide/cpp` - CPP prediction
- `POST /api/peptide/structure` - Structure prediction

### Database
- `GET /api/database/pubchem` - PubChem search
- `GET /api/database/chembl` - ChEMBL search
- `GET /api/database/pdb/{id}` - Fetch PDB structure

### LLM
- `POST /api/llm/query` - AI assistant query
- `POST /api/llm/analyze` - Molecule analysis

### Batch Processing
- `POST /api/batch/submit` - Submit batch job
- `GET /api/batch/status/{id}` - Job status
- `GET /api/batch/results/{id}` - Job results

## Configuration

### Settings
Access Settings through the sidebar or `Ctrl+,`:
- **Theme**: Dark / Light / System
- **Language**: English / 한국어
- **API Keys**: Anthropic API key for AI assistant
- **Visualization**: Default view mode, hydrogen display
- **Predictions**: Auto-predict settings

### Environment Variables
Create a `.env` file in the backend directory:
```env
ANTHROPIC_API_KEY=your_api_key_here
```

## Keyboard Shortcuts

| Shortcut | Action |
|----------|--------|
| `Ctrl+N` | New Analysis |
| `Ctrl+O` | Open File |
| `Ctrl+S` | Save Results |
| `Ctrl+Shift+E` | Export |
| `Ctrl+,` | Settings |
| `Ctrl+Shift+D` | Toggle Dark Mode |
| `Ctrl+1-7` | Navigate to modules |

## Technology Stack

- **Frontend**: Electron, React 18, TypeScript, Tailwind CSS
- **Backend**: Python, FastAPI, RDKit
- **Database**: SQLite (local), with cloud sync capability
- **Visualization**: 3Dmol.js
- **AI**: Claude API (Anthropic)
- **State Management**: Zustand, React Query

## Performance Targets

- App startup: < 3 seconds
- Molecule rendering: < 500ms
- Single property prediction: < 2 seconds
- Batch processing: > 100 compounds/minute
- Memory usage: < 500MB idle

## Contributing

1. Fork the repository
2. Create your feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

- RDKit for cheminformatics
- 3Dmol.js for molecular visualization
- Anthropic for Claude AI integration
- RCSB PDB, PubChem, ChEMBL for compound data

## Support

- Documentation: [Wiki](https://github.com/thorl-platform/moltbot/wiki)
- Issues: [GitHub Issues](https://github.com/thorl-platform/moltbot/issues)
- Email: support@thorl-platform.com
