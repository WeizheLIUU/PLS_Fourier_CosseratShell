	void configure(const ShellHookeLawForceField<DataTypes> &owner)
		{
			nRods = owner.d_nRods.getValue();
			nSections = owner.d_nSections.getValue();
			length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		drawStrainEnergy = owner.d_drawStrainEnergy.getValue();
		drawColorQuantity = owner.d_drawColorQuantity.getValue();
		drawAutoRange = owner.d_drawAutoRange.getValue();
		drawEnergyMin = owner.d_drawEnergyMin.getValue();
		drawEnergyMax = owner.d_drawEnergyMax.getValue();
		drawOverlayAlpha = owner.d_drawOverlayAlpha.getValue();
		drawSamplesPerSection = std::max(1u, owner.d_drawSamplesPerSection.getValue());
		drawSamplesPerStrip = std::max(1u, owner.d_drawSamplesPerStrip.getValue());
		H = makeShellMaterialMatrix(owner.d_youngModulus.getValue(),
									owner.d_poissonRatio.getValue(),
									owner.d_shellThickness.getValue(),
									owner.d_shearCorrection.getValue(),
									owner.d_drillingCorrection.getValue(),
									owner.d_constitutiveModel.getValue());
		useEnergyGradientResidual = owner.d_useEnergyGradientResidual.getValue();
		for (int c = 0; c < 6; ++c) {
			Vec6d e = Vec6d::Zero();
			e[c] = 1.0;
			adBasisMatrices[static_cast<std::size_t>(c)] = adSE3(e);
		}

		xNodes.resize(static_cast<std::size_t>(nSections) + 1);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		rodLengths.assign(nRods, length);
		const auto &rodLengthData = owner.d_rodLengths.getValue();
		if (rodLengthData.size() == nRods) {
			for (unsigned int rod = 0; rod < nRods; ++rod) {
				const double value = static_cast<double>(rodLengthData[rod]);
				rodLengths[rod] = value > 1.0e-12 ? value : length;
			}
		}
		rodXNodes.assign(nRods, std::vector<double>(static_cast<std::size_t>(nSections) + 1, 0.0));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int i = 0; i <= nSections; ++i)
				rodXNodes[rod][i] = rodLengths[rod] * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = Cosserat::shell::makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		const auto generatedRotations = Cosserat::shell::makeRodBaseRotations(generatedBases, geometryMode, closed);
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = generatedRotations[a];
			rodBases[a].r = generatedBases[a];
		}

		buildStripMaterialMatrices();
		buildStripTopologyCache();
		buildGaussPoints();
		invalidateCache();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes.empty() ? xNodes : rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
	}

	RodState rodStateAtGauss(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int rod,
							 const GaussPoint &gp) const
	{
		return rodStateAtSectionS(q, starts, rod, gp.section, localS(gp, rod));
	}

	void buildStripMaterialMatrices()
	{
		stripMaterialH.clear();
		stripMaterialH.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripMaterialH.push_back(H);
	}

	void buildStripTopologyCache()
	{
		stripTopologyCache.clear();
		stripTopologyCache.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripTopologyContext topo;
			topo.strip = strip;
			topo.leftRod = left;
			topo.rightRod = right;
			topo.active = activeDofs(nSections, left, right);
			topo.activePos = activePositions(qSize(), topo.active);
			topo.m = static_cast<Eigen::Index>(topo.active.size());
			topo.leftSectionLocals.reserve(nSections);
			topo.rightSectionLocals.reserve(nSections);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				topo.leftSectionLocals.push_back(sectionLocalIndices(nSections, left, sec, topo.activePos));
				topo.rightSectionLocals.push_back(sectionLocalIndices(nSections, right, sec, topo.activePos));
			}
			stripTopologyCache.push_back(std::move(topo));
		}
	}

	const Mat12d &materialMatrixForStrip(const unsigned int strip) const
	{
		if (strip < stripMaterialH.size())
			return stripMaterialH[strip];
		return H;
	}

		void buildReference(const VecCoord &rest)
		{
			referenceXi.clear();
			referenceRest = rest;
			invalidateCache();
			if (rest.size() != stateEntryCount())
				return;
			referenceXi.reserve(gaussPoints.size());
			const auto q = toSectionStrains(rest, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, rodBases, rodXNodes);
			const auto rodPointStates = buildRodPointCache(q, starts);
			for (const auto &gp : gaussPoints)
				referenceXi.push_back(shellStrain(q, starts, rodPointStates, gp).Xi);
	}

		void invalidateCache()
		{
			assemblyCacheValid = false;
			assemblyCacheHasTangent = false;
			assemblyCacheGeometric = false;
			assemblyCacheBaseTerms = false;
			assemblyCacheBaseTangent = false;
			assemblyCacheX.clear();
			assemblyCache = AssemblyResult();
		}

		bool sameCoords(const VecCoord &a, const VecCoord &b) const
		{
			if (a.size() != b.size())
				return false;
			for (std::size_t i = 0; i < a.size(); ++i)
				for (int c = 0; c < 6; ++c)
					if (a[i][c] != b[i][c])
						return false;
			return true;
		}

		bool sameBases(const std::vector<Transform> &a, const std::vector<Transform> &b) const
		{
			if (a.size() != b.size())
				return false;
			for (std::size_t i = 0; i < a.size(); ++i) {
				if (!a[i].R.isApprox(b[i].R, 0.0) || !a[i].r.isApprox(b[i].r, 0.0))
					return false;
			}
			return true;
		}

		std::vector<Transform> currentRodBases(const ShellHookeLawForceField<DataTypes> &owner,
											   const bool useLinkedBaseStates) const
		{
			return Cosserat::shell::readLinkedRodBases(owner.l_baseFrameStates, rodBases, nRods, useLinkedBaseStates);
		}

	bool hasPerRodBaseForceState(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return Cosserat::shell::hasIndependentRodBaseStates(owner.l_baseFrameStates, nRods);
	}

	bool shouldAssembleBaseTerms(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return owner.d_assembleBaseFrameForces.getValue()
			&& owner.d_useBaseFrameStatesInAssembly.getValue()
			&& owner.d_baseFrameStatesAreIndependent.getValue()
			&& hasPerRodBaseForceState(owner);
	}

	bool shouldAssembleBaseTangent(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return shouldAssembleBaseTerms(owner)
			&& owner.d_assembleBaseFrameTangent.getValue();
	}

			const AssemblyResult &assembleCached(const VecCoord &x,
											 const bool needTangent,
											 const bool needGeometric,
											 const ShellHookeLawForceField<DataTypes> &owner)
			{
				const std::vector<Transform> bases = currentRodBases(
						owner, owner.d_useBaseFrameStatesInAssembly.getValue());
				const bool needBaseTerms = shouldAssembleBaseTerms(owner);
				const bool needBaseTangent = needTangent && shouldAssembleBaseTangent(owner);
				const bool cacheUsable = assemblyCacheValid
								  && sameCoords(assemblyCacheX, x)
								  && sameBases(assemblyCacheBases, bases)
								  && assemblyCacheBaseTerms == needBaseTerms
								  && assemblyCacheBaseTangent == needBaseTangent
								  && (!needTangent || (assemblyCacheHasTangent && assemblyCacheGeometric == needGeometric));
				if (!cacheUsable) {
					assemblyCache = assemble(x, bases, needTangent, needGeometric, needBaseTerms, needBaseTangent);
					assemblyCacheX = x;
					assemblyCacheBases = bases;
					assemblyCacheValid = true;
					assemblyCacheHasTangent = needTangent;
					assemblyCacheGeometric = needGeometric;
					assemblyCacheBaseTerms = needBaseTerms;
					assemblyCacheBaseTangent = needBaseTangent;
			}
			return assemblyCache;
		}

	using SecondTrace = Cosserat::shell::PcsSecondTrace;

	using FirstTrace = std::pair<std::vector<MatX6d>, std::vector<MatX6d>>;

	struct ExactSectionStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
	};

	using ExactStepCache = std::vector<std::vector<ExactSectionStep>>;

	struct ExactPointStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
		RodState state;
	};

	using ExactPointCache = std::vector<std::vector<ExactPointStep>>;
	using RodPointCache = std::vector<std::vector<RodState>>;

	struct RodCompactTrace {
		std::vector<MatX6d> exactStarts;
		SecondTrace second;
	};

	using RodCompactTraceCache = std::vector<RodCompactTrace>;

	struct StripAssemblyContext {
		unsigned int strip = 0;
		unsigned int leftRod = 0;
		unsigned int rightRod = 0;
	std::vector<int> active;
	std::vector<int> activePos;
	Eigen::Index m = 0;
	std::vector<std::array<int, 6>> leftSectionLocals;
	std::vector<std::array<int, 6>> rightSectionLocals;
	FirstTrace exactLeft;
		FirstTrace exactRight;
		FirstTrace taylorLeft;
		FirstTrace taylorRight;
		std::vector<MatX6d> exactCompactLeftStarts;
		std::vector<MatX6d> exactCompactRightStarts;
		SecondTrace secondLeft;
		SecondTrace secondRight;
		SecondTrace secondCompactLeft;
		SecondTrace secondCompactRight;
		const RodCompactTrace *leftCompact = nullptr;
		const RodCompactTrace *rightCompact = nullptr;
	};

		AssemblyResult assemble(const VecCoord &x,
								const std::vector<Transform> &bases,
								const bool needTangent,
								const bool needGeometric,
								const bool needBaseTerms,
								const bool needBaseTangent) const
		{
		const bool useTangentBlocks = needTangent;
		AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);

			const auto q = toSectionStrains(x, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
		const AdCache adCache = buildAdCache(q);
		const ExactStepCache exactSteps = needTangent ? buildExactStepCache(q) : ExactStepCache{};
		const ExactPointCache exactPointSteps = needTangent ? buildExactPointStepCache(q, starts) : ExactPointCache{};
		const RodPointCache rodPointStates = needTangent
												? rodPointCacheFromExactPointSteps(exactPointSteps)
												: buildRodPointCache(q, starts);
		const RodCompactTraceCache compactTraceCache =
				needTangent ? buildRodCompactTraceCache(q, adCache, exactSteps) : RodCompactTraceCache{};
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			stripContexts.push_back(buildStripContext(q, adCache, strip, needTangent, exactSteps, compactTraceCache));
		}

			if (shouldUseParallelAssembly(needTangent)) {
				result = assembleParallel(q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
										  needTangent, needGeometric, useTangentBlocks, needBaseTerms, needBaseTangent, bases);
			} else {
				addGaussRange(result, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
							  needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, 0, gaussPoints.size());
			}
			return result;
			}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
	using StartPoses = std::vector<std::vector<Transform>>;

	struct Cache {
		Vec12d S = Vec12d::Zero();
		Mat12d materialH = Mat12d::Zero();
		Mat12x Bpcs;
		Mat12x Bzeta;
		MatX6d zeta;
		MatX6d compactZetaLeft;
		MatX6d compactZetaRight;
		MatX6d compactBzeta1Left;
		MatX6d compactBzeta1Right;
		MatX6d compactBzeta2Left;
		MatX6d compactBzeta2Right;
		Tensor6 Z;
		Tensor6 dZdx1;
		Tensor6 dZdx2;
		Tensor6 compactZLeft;
		Tensor6 compactZRight;
		Tensor6 compactDZdx1Left;
		Tensor6 compactDZdx1Right;
		Tensor6 compactDZdx2Left;
		Tensor6 compactDZdx2Right;
		Mat6d Axi1 = Mat6d::Zero();
		Mat6d Axi2 = Mat6d::Zero();
		Eigen::Index compactRows = 0;
		double compactLeftScale = 1.0;
		double compactRightScale = 0.0;
		double compactInvH = 1.0;
	};

	AssemblyResult makeEmptyAssembly(const bool needTangent,
									 const bool useTangentBlocks = false,
									 const bool needBaseTerms = false,
									 const bool needBaseTangent = false) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		result.hasBaseTerms = needBaseTerms;
		if (needBaseTerms) {
			const Eigen::Index b = static_cast<Eigen::Index>(baseDofCount());
			result.baseForce = Eigen::VectorXd::Zero(b);
			if (needTangent && needBaseTangent) {
				result.qBaseTangent = MatXd::Zero(n, b);
				result.baseQTangent = MatXd::Zero(b, n);
				result.baseTangent = MatXd::Zero(b, b);
			}
		}
		const std::size_t cellCount = static_cast<std::size_t>(stripCount()) * nSections;
		result.cellEnergyDensity.assign(cellCount, 0.0);
		result.cellStrainNorm.assign(cellCount, 0.0);
		result.cellMeasure.assign(cellCount, 0.0);
		if (needTangent && useTangentBlocks)
			result.tangentBlocks = std::make_shared<TangentBlocks>(makeEmptyTangentBlocks());
		else if (needTangent)
			result.tangent = MatXd::Zero(n, n);
		return result;
	}

		bool shouldUseParallelAssembly(const bool needTangent) const
		{
			SOFA_UNUSED(needTangent);
			return parallelAssembly
				&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
				&& assemblyThreadCount() > 1;
		}

		unsigned int assemblyThreadCount() const
		{
			const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
			const unsigned int autoThreads = hardware;
			const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
			return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
		}

	void addGaussContribution(AssemblyResult &result,
							  const SectionStrains &q,
							  const StartPoses &starts,
							  const AdCache &adCache,
							  const RodPointCache &rodPointStates,
							  const ExactPointCache &exactPointSteps,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
							  const bool needGeometric,
								  const bool needBaseTerms,
								  const bool needBaseTangent,
								  const std::vector<Transform> &bases,
								  const std::size_t gpIndex) const
		{
			const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(q, starts, rodPointStates, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		const double energyDensity = 0.5 * delta.dot(S);
		result.energy += gp.weight * energyDensity;
		const std::size_t cellIndex = static_cast<std::size_t>(gp.strip) * nSections + gp.section;
		if (cellIndex < result.cellEnergyDensity.size()) {
			result.cellEnergyDensity[cellIndex] += gp.weight * energyDensity;
			result.cellStrainNorm[cellIndex] += gp.weight * delta.norm();
			result.cellMeasure[cellIndex] += gp.weight;
		}

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			Cache cache = buildCacheSecond(q, starts, adCache, exactPointSteps, gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache, needGeometric);
				if (needBaseTerms && needBaseTangent)
					addBaseForceAndTangent(result, gp.weight, context, cache, state, bases, Hg, q, gp);
				else if (needBaseTerms)
					addBaseForceOnly(result, gp.weight, context, state, bases, S, q, gp);
		} else {
			Cache cache = buildCacheFirst(q, starts, adCache, gp, state, context, S);
			cache.materialH = Hg;
			addForceOnly(result, gp.weight, context.active, cache);
			if (needBaseTerms)
				addBaseForceOnly(result, gp.weight, context, state, bases, S, q, gp);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const SectionStrains &q,
					   const StartPoses &starts,
					   const AdCache &adCache,
					   const RodPointCache &rodPointStates,
					   const ExactPointCache &exactPointSteps,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needGeometric,
					   const bool needBaseTerms,
					   const bool needBaseTangent,
					   const std::vector<Transform> &bases,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
								 needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, gpIndex);
	}

		AssemblyResult assembleParallel(const SectionStrains &q,
										const StartPoses &starts,
										const AdCache &adCache,
										const RodPointCache &rodPointStates,
										const ExactPointCache &exactPointSteps,
										const std::vector<StripAssemblyContext> &stripContexts,
										const bool needTangent,
										const bool needGeometric,
										const bool useTangentBlocks,
										const bool needBaseTerms,
										const bool needBaseTangent,
										const std::vector<Transform> &bases) const
		{
			const unsigned int threadCount = assemblyThreadCount();
			const std::size_t n = gaussPoints.size();
			const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
			std::vector<std::future<AssemblyResult>> futures;
			futures.reserve(threadCount);

			for (std::size_t begin = 0; begin < n; begin += chunkSize) {
				const std::size_t end = std::min(n, begin + chunkSize);
				futures.emplace_back(std::async(std::launch::async,
					[this, &q, &starts, &adCache, &rodPointStates, &exactPointSteps, &stripContexts,
					 &bases, needTangent, needGeometric, useTangentBlocks, needBaseTerms,
					 needBaseTangent, begin, end]() {
						AssemblyResult local = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
						addGaussRange(local, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
										  needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, begin, end);
						return local;
					}));
			}

			AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
			for (auto &future : futures) {
				AssemblyResult local = future.get();
				result.force.noalias() += local.force;
				if (result.hasBaseTerms && local.hasBaseTerms) {
					result.baseForce.noalias() += local.baseForce;
					if (needTangent && needBaseTangent) {
						result.qBaseTangent.noalias() += local.qBaseTangent;
						result.baseQTangent.noalias() += local.baseQTangent;
						result.baseTangent.noalias() += local.baseTangent;
					}
				}
				if (needTangent && result.tangentBlocks && local.tangentBlocks)
					mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
				else if (needTangent)
					result.tangent.noalias() += local.tangent;
				result.energy += local.energy;
				for (std::size_t i = 0; i < result.cellEnergyDensity.size()
					 && i < local.cellEnergyDensity.size()
					 && i < result.cellStrainNorm.size()
					 && i < local.cellStrainNorm.size()
					 && i < result.cellMeasure.size()
					 && i < local.cellMeasure.size(); ++i) {
					result.cellEnergyDensity[i] += local.cellEnergyDensity[i];
					result.cellStrainNorm[i] += local.cellStrainNorm[i];
					result.cellMeasure[i] += local.cellMeasure[i];
				}
			}
			return result;
		}

	void buildGaussPoints()
	{
		gaussPoints.clear();
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = 0.5 * (sectionLength(left, sec) + sectionLength(right, sec));
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double sh = abscissae[shIndex];
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.axialPoint = 2u * sec + static_cast<unsigned int>(shIndex);
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
						gp.y = y;
						gp.h = h;
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
	}

	AdCache buildAdCache(const SectionStrains &q) const
	{
		return Cosserat::shell::buildAdCache(q);
	}

	double stripWidth(const unsigned int strip) const
	{
		const auto [left, right] = stripPair(strip);
		return (rodBases[right].r - rodBases[left].r).norm();
	}

	std::pair<unsigned int, unsigned int> stripPair(const unsigned int strip) const
	{
		const unsigned int left = strip;
		const unsigned int right = closed ? ((strip + 1) % nRods) : (strip + 1);
		return {left, right};
	}

	ShellState shellStrain(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const RodPointCache &rodPointStates,
						   const GaussPoint &gp) const
	{
		SOFA_UNUSED(q);
		SOFA_UNUSED(starts);
		ShellState state;
		state.strip = gp.strip;
		const StripTopologyContext &topo = stripTopologyCache[gp.strip];
		const unsigned int left = topo.leftRod;
		const unsigned int right = topo.rightRod;
		state.leftRod = left;
		state.rightRod = right;
		state.left = rodPointStates[left][gp.axialPoint];
		state.right = rodPointStates[right][gp.axialPoint];
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = gp.lambda;

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d A = R0.transpose() * R1;
		const Vec3d theta = so3Log(A);
		const Mat3d Srot = so3Exp(state.lambda * theta);
		state.g.R = R0 * Srot;
		state.g.r = (1.0 - state.lambda) * r0 + state.lambda * r1;

		const Vec3d thetaS = so3RightJacobianInv(theta) * (k1 - A.transpose() * k0);
		const Vec3d kappa1 = Srot.transpose() * k0
							+ so3RightJacobian(state.lambda * theta) * (state.lambda * thetaS);
		const Vec3d Gamma1 = state.g.R.transpose()
							* ((1.0 - state.lambda) * (R0 * G0) + state.lambda * (R1 * G1));
		const Vec3d kappa2 = theta / state.h;
		const Vec3d Gamma2 = state.g.R.transpose() * (r1 - r0) / state.h;

		state.xi1 << kappa1, Gamma1;
		state.xi2 << kappa2, Gamma2;
		state.Xi << state.xi1, state.xi2;
		return state;
	}

	ShellState shellStrainAt(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int strip,
							 const double u,
							 const double lambda) const
	{
		GaussPoint gp;
		gp.strip = strip;
		const double scaled = std::clamp(u, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(section)));
		gp.section = section;
		gp.x = u;
		gp.alpha = alpha;
		gp.s = alpha * 0.5 * (sectionLength(stripTopologyCache[strip].leftRod, section)
							   + sectionLength(stripTopologyCache[strip].rightRod, section));
		gp.h = stripWidth(strip);
		gp.lambda = lambda;

		ShellState state;
		state.strip = strip;
		const StripTopologyContext &topo = stripTopologyCache[strip];
		state.leftRod = topo.leftRod;
		state.rightRod = topo.rightRod;
		state.left = rodStateAtSectionS(q, starts, state.leftRod, section, alpha * sectionLength(state.leftRod, section));
		state.right = rodStateAtSectionS(q, starts, state.rightRod, section, alpha * sectionLength(state.rightRod, section));
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = lambda;

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d A = R0.transpose() * R1;
		const Vec3d theta = so3Log(A);
		const Mat3d Srot = so3Exp(lambda * theta);
		state.g.R = R0 * Srot;
		state.g.r = (1.0 - lambda) * r0 + lambda * r1;

		const Vec3d thetaS = so3RightJacobianInv(theta) * (k1 - A.transpose() * k0);
		const Vec3d kappa1 = Srot.transpose() * k0
							+ so3RightJacobian(lambda * theta) * (lambda * thetaS);
		const Vec3d Gamma1 = state.g.R.transpose()
							* ((1.0 - lambda) * (R0 * G0) + lambda * (R1 * G1));
		const Vec3d kappa2 = theta / state.h;
		const Vec3d Gamma2 = state.g.R.transpose() * (r1 - r0) / state.h;

		state.xi1 << kappa1, Gamma1;
		state.xi2 << kappa2, Gamma2;
		state.Xi << state.xi1, state.xi2;
		return state;
	}
