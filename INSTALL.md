# MolViewer 설치 가이드

이 문서는 MolViewer를 설치하고 실행하는 방법을 단계별로 설명합니다.

## 빠른 시작 (Quick Start)

```bash
# 1. 저장소 클론
git clone <repository-url>
cd SEIHWAN

# 2. 가상환경 생성 및 활성화
python -m venv venv
source venv/bin/activate  # Linux/Mac
# 또는 venv\Scripts\activate  # Windows

# 3. 의존성 설치 및 빌드
chmod +x build.sh
./build.sh  # Linux/Mac
# 또는 python -m pip install -r requirements.txt  # Windows

# 4. 서버 실행
python app.py

# 5. 브라우저에서 http://localhost:5000/viewer 접속
```

## 상세 설치 과정

### 1. 시스템 요구사항

#### Linux (Ubuntu/Debian)
```bash
sudo apt-get update
sudo apt-get install -y \
    python3 \
    python3-pip \
    python3-venv \
    build-essential \
    cmake \
    git
```

#### macOS
```bash
# Homebrew 설치 (없는 경우)
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"

# 필수 도구 설치
brew install python cmake git
```

#### Windows
1. [Python 3.8+](https://www.python.org/downloads/) 설치
2. [Visual Studio Build Tools](https://visualstudio.microsoft.com/downloads/) 설치
3. [CMake](https://cmake.org/download/) 설치
4. [Git](https://git-scm.com/download/win) 설치

### 2. 저장소 클론

```bash
git clone <repository-url>
cd SEIHWAN
```

### 3. Python 가상환경 설정

```bash
# 가상환경 생성
python3 -m venv venv

# 가상환경 활성화
# Linux/Mac:
source venv/bin/activate

# Windows (Command Prompt):
venv\Scripts\activate.bat

# Windows (PowerShell):
venv\Scripts\Activate.ps1
```

가상환경이 활성화되면 프롬프트 앞에 `(venv)`가 표시됩니다.

### 4. 의존성 설치

#### Option A: 자동 빌드 (Linux/Mac)
```bash
chmod +x build.sh
./build.sh
```

#### Option B: 수동 설치
```bash
# Python 패키지 설치
pip install -r requirements.txt

# C++ 모듈 빌드 (선택사항)
python setup.py build_ext --inplace
```

**참고**: C++ 모듈 빌드가 실패해도 애플리케이션은 작동합니다. 단, 성능이 저하될 수 있습니다.

### 5. 설치 확인

```bash
# Python 패키지 확인
pip list

# 다음 패키지들이 설치되어 있어야 합니다:
# - Flask
# - biopython
# - numpy
# - flask-cors
# - pybind11 (C++ 빌드 시)

# C++ 모듈 확인 (선택사항)
python -c "import molviewer_cpp; print('C++ module loaded successfully!')"
```

## 실행

### 개발 서버 실행

```bash
python app.py
```

서버가 시작되면 다음과 같은 메시지가 표시됩니다:
```
* Running on http://127.0.0.1:5000
* Debug mode: on
```

### 브라우저에서 접속

- **새 고성능 뷰어**: http://localhost:5000/viewer
- **레거시 뷰어**: http://localhost:5000/

## 문제 해결

### C++ 모듈 빌드 실패

**증상**: `python setup.py build_ext --inplace` 명령 실패

**해결책**:
1. CMake 버전 확인 (3.12 이상 필요)
   ```bash
   cmake --version
   ```

2. 컴파일러 확인
   ```bash
   # Linux/Mac
   g++ --version
   clang++ --version

   # Windows
   # Visual Studio Build Tools 설치 확인
   ```

3. pybind11 재설치
   ```bash
   pip install --upgrade pybind11
   ```

4. 수동 빌드 시도
   ```bash
   cd cpp_modules
   mkdir build && cd build
   cmake ..
   make  # Linux/Mac
   # 또는 MSBuild molviewer.sln  # Windows
   ```

### ImportError: No module named 'molviewer_cpp'

**원인**: C++ 모듈이 빌드되지 않았거나 경로 문제

**해결책**:
- 이 오류는 무시해도 됩니다. Python 폴백 코드가 사용됩니다.
- C++ 가속이 필요하면 위의 "C++ 모듈 빌드 실패" 섹션 참조

### 포트 5000이 이미 사용 중

**증상**: `Address already in use`

**해결책**:
```bash
# 다른 포트로 실행
# app.py 파일의 마지막 줄 수정:
# app.run(debug=True, port=8000)

# 또는 사용 중인 프로세스 종료
# Linux/Mac:
lsof -ti:5000 | xargs kill -9

# Windows:
netstat -ano | findstr :5000
taskkill /PID <PID> /F
```

### 브라우저에서 3D 뷰어가 표시되지 않음

**원인**: WebGL 지원 문제

**해결책**:
1. 최신 브라우저 사용 (Chrome, Firefox, Edge, Safari)
2. WebGL 지원 확인: https://get.webgl.org/
3. 브라우저 하드웨어 가속 활성화
   - Chrome: `chrome://settings/` → 시스템 → "하드웨어 가속 사용"
   - Firefox: `about:preferences` → 일반 → 성능 → "하드웨어 가속 사용"

### PDB 다운로드 실패

**원인**: 네트워크 연결 또는 RCSB 서버 문제

**해결책**:
1. 인터넷 연결 확인
2. 방화벽/프록시 설정 확인
3. PDB ID 정확성 확인 (정확히 4자리)
4. 파일 업로드 기능 사용

## 프로덕션 배포

### Gunicorn 사용 (Linux/Mac)

```bash
# Gunicorn 설치
pip install gunicorn

# 서버 실행
gunicorn -w 4 -b 0.0.0.0:5000 app:app
```

### Nginx 리버스 프록시

```nginx
server {
    listen 80;
    server_name your-domain.com;

    location / {
        proxy_pass http://127.0.0.1:5000;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
    }

    location /static {
        alias /path/to/SEIHWAN/static;
    }
}
```

### Docker

```dockerfile
FROM python:3.9

WORKDIR /app

COPY requirements.txt .
RUN pip install -r requirements.txt

COPY . .

EXPOSE 5000

CMD ["gunicorn", "-w", "4", "-b", "0.0.0.0:5000", "app:app"]
```

```bash
# 빌드
docker build -t molviewer .

# 실행
docker run -p 5000:5000 molviewer
```

## 업데이트

```bash
# 최신 코드 가져오기
git pull origin main

# 의존성 업데이트
pip install --upgrade -r requirements.txt

# C++ 모듈 재빌드 (필요한 경우)
python setup.py build_ext --inplace
```

## 제거

```bash
# 가상환경 비활성화
deactivate

# 디렉토리 삭제
cd ..
rm -rf SEIHWAN
```

## 추가 리소스

- [Flask 문서](https://flask.palletsprojects.com/)
- [Three.js 문서](https://threejs.org/docs/)
- [BioPython 튜토리얼](https://biopython.org/wiki/Category:Tutorial)
- [pybind11 문서](https://pybind11.readthedocs.io/)

## 지원

문제가 발생하면 다음을 확인하세요:
1. [README.md](README.md) - 프로젝트 개요 및 기능
2. [GitHub Issues](https://github.com/your-repo/issues) - 버그 리포트 및 기능 요청
3. 로그 파일 확인 - 자세한 오류 메시지

---

Happy molecular viewing! 🧬✨
