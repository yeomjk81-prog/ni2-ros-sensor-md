# GitHub + Zenodo 코드 Deposition 가이드

## 전체 흐름

```
코드 정리 → GitHub 레포 생성 → Zenodo 연동 → Release 생성 → DOI 발급 → 논문에 기재
```

---

## Step 1: GitHub 레포 생성

### 1-1. GitHub에서 새 레포 만들기

1. https://github.com/new 접속
2. 설정:
   - **Repository name**: `ni2-ros-sensor-md`
   - **Description**: `MD simulation analysis code for Ni²⁺ ROS sensor protein (Apo/Ni²⁺/Ni³⁺ three-state comparison)`
   - **Public** 선택 (논문 코드는 public이어야 함)
   - **Add .gitignore**: 선택하지 않음 (이미 만들어둠)
   - **Add a license**: 선택하지 않음 (이미 만들어둠)
3. **Create repository** 클릭

### 1-2. 로컬에서 코드 업로드

터미널에서:

```bash
# code_deposition 폴더로 이동
cd /path/to/code_deposition

# git 초기화
git init
git add .
git commit -m "Initial commit: 3-state MD analysis for Ni2+ ROS sensor"

# GitHub 연결
git branch -M main
git remote add origin https://github.com/[username]/ni2-ros-sensor-md.git
git push -u origin main
```

### 1-3. 레포 구조 확인

업로드 후 GitHub에서 아래 구조가 보여야 합니다:

```
ni2-ros-sensor-md/
├── .gitignore
├── CITATION.cff          ← GitHub "Cite this repository" 버튼 활성화
├── LICENSE               ← MIT License
├── README.md             ← 프로젝트 설명, 사용법, parameters
├── analysis_3state.py    ← 메인 분석 스크립트
├── example_usage.sh      ← 실행 예시
└── requirements.txt      ← Python 의존성
```

---

## Step 2: Zenodo 연동

### 2-1. Zenodo 계정 만들기

1. https://zenodo.org 접속
2. **Sign Up** → **Log in with GitHub** 선택 (GitHub 계정으로 바로 연동)

### 2-2. GitHub 연동 활성화

1. Zenodo 로그인 후 우측 상단 이름 클릭 → **GitHub**
2. GitHub 레포 목록이 표시됨
3. `ni2-ros-sensor-md` 옆의 토글을 **ON**으로 전환
4. (처음이면 GitHub에서 Zenodo 앱 권한 승인 필요)

---

## Step 3: GitHub Release 생성 → DOI 자동 발급

### 3-1. Release 만들기

1. GitHub 레포 페이지 → 우측 **Releases** → **Create a new release**
2. 설정:
   - **Tag**: `v1.0.0`
   - **Release title**: `v1.0.0 — Manuscript submission version`
   - **Description**:
     ```
     Initial release accompanying manuscript submission.
     
     Three-state MD analysis (Apo/Ni²⁺/Ni³⁺) of a designed
     Ni²⁺ ROS sensor protein (108 aa).
     
     Simulations: OpenMM 8.4, AMBER ff14SB, 50 ns per state.
     Analysis: RMSD, RMSF, PCA, SASA, Rg, contact maps.
     ```
3. **Publish release** 클릭

### 3-2. DOI 확인

1. Release 발행 후 1~2분 내에 Zenodo가 자동으로 아카이빙
2. Zenodo 대시보드 (https://zenodo.org/me/uploads) 에서 확인
3. DOI가 발급됨: `10.5281/zenodo.XXXXXXX`

---

## Step 4: 논문에 기재

### Data Availability Statement 예시

```
Code Availability:
All analysis scripts used in this study are deposited on Zenodo
(https://doi.org/10.5281/zenodo.XXXXXXX) and are available on GitHub
(https://github.com/[username]/ni2-ros-sensor-md). MD trajectory
files are available from the corresponding author upon reasonable request.
```

### Methods 섹션 끝에 추가

```
Software and Data Availability:
... All analysis scripts are deposited on Zenodo with DOI: 10.5281/zenodo.XXXXXXX.
```

### CITATION.cff 업데이트

DOI 발급 후 `CITATION.cff` 파일의 주석 처리된 부분을 채워넣으세요:
- 저자 이름, ORCID
- 논문 제목, 저널명, DOI

---

## Step 5: 논문 수정(Revision) 시

리뷰어 코멘트로 코드를 수정한 경우:

```bash
# 수정 후 커밋
git add .
git commit -m "Revision: added replica analysis per reviewer request"
git push

# 새 Release 생성
# Tag: v1.1.0, Title: "v1.1.0 — Revised version"
```

Zenodo가 자동으로 새 버전을 아카이빙합니다. 기존 DOI는 유지되면서 "All versions" DOI가 항상 최신 버전을 가리킵니다.

---

## 체크리스트

논문 제출 전 확인사항:

- [ ] GitHub 레포가 **Public**으로 설정되어 있는가?
- [ ] README.md에 사용법이 명확히 설명되어 있는가?
- [ ] requirements.txt로 환경 재현이 가능한가?
- [ ] LICENSE 파일이 포함되어 있는가?
- [ ] CITATION.cff에 저자 정보가 채워져 있는가?
- [ ] Zenodo DOI가 발급되었는가?
- [ ] 논문 Data Availability에 DOI가 기재되었는가?
- [ ] 코드만으로 (trajectory 파일 제공 시) 모든 figure 재현 가능한가?

---

## 추가 팁

- **Trajectory 파일**이 크면 (>100 MB) GitHub에 올리지 마세요. `.gitignore`에서 이미 제외해뒀습니다. 대신 Zenodo에 별도 데이터 deposit을 하거나, 논문에 "available upon request"로 기재하세요.

- **Zenodo Sandbox** (https://sandbox.zenodo.org) 에서 먼저 테스트할 수 있습니다. Sandbox에서 만든 DOI는 실제로 유효하지 않으니 연습용으로만 사용하세요.

- 일부 저널 (PLOS, eLife, Nature 등)은 submission 시점에 이미 코드 접근이 가능해야 합니다. Release를 논문 제출 전에 만들어두세요.
